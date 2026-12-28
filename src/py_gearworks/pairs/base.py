"""Shared parts of pairs and planetary sets: base classes, parameters per gear."""

import inspect
import warnings
from abc import ABC, abstractmethod
from collections.abc import Sequence
from dataclasses import KW_ONLY, dataclass, field, fields, is_dataclass, replace
from numbers import Real
from typing import Any, ClassVar, Generic, TypeVar

import numpy as np

from py_gearworks.defs import RIGHT
from py_gearworks.engine.domain import Placement
from py_gearworks.engine.gear import Gear
from py_gearworks.mesh import GearMesh
from py_gearworks.presets.common import PresetGear

T = TypeVar("T")

_NO_DEFAULT: Any = object()

DEFAULT_BACKLASH = 0.1
"""Default backlash of the pairs, circumferential, in modules."""


class PerGear(Generic[T]):
    """Dataclass field with one value for each gear of a pair or planetary set.

    Set it to one value for all gears, or to one for each: two on a pair, three on a set
    (sun, planet, ring). It is always read as a list, so the value of one gear can be
    changed too: ``pair.profile_shift[0] = 0.3``.
    """

    def __init__(self, default: T | tuple[T, ...] = _NO_DEFAULT):
        self.default = default

    def __set_name__(self, owner: type, name: str):
        self.name = name

    def __get__(self, obj, owner=None) -> list[T]:
        if obj is None:
            # this is how a dataclass asks for the default
            if self.default is _NO_DEFAULT:
                raise AttributeError(f"{self.name} has no default.")
            return self.default  # type: ignore[return-value]
        return obj.__dict__[self.name]

    def __set__(self, obj, value: T | Sequence[T]):
        count = len(type(obj).GEARS)
        values = [value] * count if np.ndim(value) == 0 else list(value)
        if len(values) != count:
            needed = {2: "two", 3: "three"}.get(count, count)
            raise ValueError(
                f"{self.name} needs one value for all gears or {needed} values, got "
                f"{len(values)}."
            )
        obj.__dict__[self.name] = values


@dataclass(eq=False)
class GearParameters(ABC):
    """Parameters of gears that work together. The base of pairs and planetary sets.

    Owns the parameters, and generates the gears from them. Any parameter can be changed
    at any time. The gears are made again on every call of `gears`, `mesh` or
    `build_parts`, so they always follow the parameters. In return, changing a generated
    gear has no effect here.

    Parameters marked "per gear" take one value for all gears, or one for each, see
    `PerGear`. The others are shared. Lengths are module coefficients, except the width
    and the ones below.

    Attributes
    ----------
    number_of_teeth : int, per gear
    module : float
    width : float, per gear
        Face width, a real length.
    addendum_coefficient, dedendum_coefficient, thinning, tip_fillet, tip_chamfer, \
tip_reduction, crowning : float, per gear
        See ToothNominal.
    backlash : float or None
        The backlash to reach. None: what the other parameters give.
    backlash_type : str
        What `backlash` means: "coefficient" (arc on the operating pitch circles, in
        modules) or "circumferential" (the same as a real length). Some classes have
        more.
    placement : Placement
        Where the first gear is.
    direction : np.ndarray
        Shape (3,). From the center of the first gear to the center of the second one in
        world coordinates, any length.
    """

    number_of_teeth: PerGear[int] = PerGear()
    module: float = 1.0
    width: PerGear[float] = PerGear(1.0)
    _: KW_ONLY
    addendum_coefficient: PerGear[float] = PerGear(1.0)
    dedendum_coefficient: PerGear[float] = PerGear(1.2)
    thinning: PerGear[float] = PerGear(0.0)
    tip_fillet: PerGear[float] = PerGear(0.0)
    tip_chamfer: PerGear[float] = PerGear(0.0)
    tip_reduction: PerGear[float] = PerGear(0.1)
    crowning: PerGear[float] = PerGear(0.0)
    backlash: float | None = DEFAULT_BACKLASH
    backlash_type: str = "coefficient"
    placement: Placement = Placement()
    direction: np.ndarray = field(default_factory=RIGHT.copy)

    GEARS: ClassVar[tuple[type[PresetGear], ...]]
    """Preset classes of the gears."""
    SHARED: ClassVar[tuple[str, ...]] = ("module",)
    """Gear parameters with the same value on all gears."""
    OPPOSITE: ClassVar[tuple[str, ...]] = ()
    """Gear parameters given for the first gear, the others have the opposite sign."""

    def __post_init__(self):
        # raises if the parameters don't fit together
        self._unplaced_mesh()

    def __setattr__(self, name: str, value):
        # a typo would be ignored silently otherwise
        if name not in self.__dataclass_fields__:
            raise AttributeError(f"{type(self).__name__} has no parameter '{name}'.")
        super().__setattr__(name, value)

    def __copy__(self):
        # with lists of its own
        return replace(self)

    @abstractmethod
    def _unplaced_mesh(self):
        """Generate the gears with the right thickness, not in their places yet."""

    def _make_gears(self, extra_thinning=0.0) -> tuple[PresetGear, ...]:
        """Generate the gears, with some thinning added: one value for all, or each."""
        extra = np.broadcast_to(extra_thinning, len(self.GEARS))
        return tuple(self._make_gear(i, float(t)) for i, t in enumerate(extra))

    def _make_gear(self, i: int, extra_thinning: float = 0.0) -> PresetGear:
        """Generate gear i, counted from 0."""
        parameters = self._gear_parameters(i)
        parameters["thinning"] += extra_thinning
        return self.GEARS[i](**parameters)

    def _gear_parameters(self, i: int) -> dict[str, Any]:
        """Preset parameters of gear i, counted from 0."""
        sign = -1 if i else 1
        return (
            {name: getattr(self, name)[i] for name in self._per_gear_names()}
            | {name: getattr(self, name) for name in self.SHARED}
            | {name: sign * getattr(self, name) for name in self.OPPOSITE}
        )

    @classmethod
    def _per_gear_names(cls) -> list[str]:
        """Names of the parameters that are the same here and on the gears."""
        return [
            f.name
            for f in fields(cls)
            if isinstance(inspect.getattr_static(cls, f.name, None), PerGear)
        ]


@dataclass(eq=False)
class GearPair(GearParameters):
    """The parameters of two gears in mesh. The base of the pair classes.

    If the center distance is not free, `backlash` is reached with thinner teeth, by the
    same amount on both gears and on top of `thinning`.

    Attributes
    ----------
    backlash_type : str
        "angle1" or "angle2" (play of a gear while the other is held, radians), besides
        the ones of GearParameters. Involute pairs have more.
    bias : float
        Where gear 2 is turned within the backlash: 0 is the middle, 1 and -1 touch the
        teeth of gear 1 after turning in the positive or negative direction.

    See Also
    --------
    GearParameters : The other attributes, and how to use them.
    """

    _: KW_ONLY
    bias: float = 0.0

    MESH: ClassVar[type[GearMesh]]

    @classmethod
    def from_gears(cls, gear1: PresetGear, gear2: PresetGear, **parameters):
        """Make a pair with the parameters of two existing gears.

        The gears are only read, not changed or kept. The pair starts at the placement
        of gear 1, and with `backlash` None: the teeth stay as thick as they are.

        Parameters
        ----------
        gear1, gear2 : PresetGear
            Made by presets of the kind the pair generates. Only their nominal
            parameters are used, with a warning if a gear was modified since.
        **parameters
            Parameters of the pair to set after that, e.g. `backlash` or `direction`.
        """
        gears = (gear1, gear2)
        for gear, expected in zip(gears, cls.GEARS, strict=True):
            if type(gear) is not expected:
                raise TypeError(
                    f"A {cls.__name__} is made from a {cls.GEARS[0].__name__} and a "
                    f"{cls.GEARS[1].__name__}, got a {type(gear).__name__} instead of "
                    f"a {expected.__name__}. The classes in py_gearworks.mesh work "
                    "with any gear."
                )
        nominals = (gear1.nominal, gear2.nominal)
        pair = cls(
            **cls._read_nominals(*nominals), placement=gear1.placement, backlash=None
        )
        for number, (gear, own) in enumerate(
            zip(gears, pair._make_gears(), strict=True), start=1
        ):
            for f in fields(own.nominal):
                value, needed = (
                    getattr(nominal, f.name) for nominal in (gear.nominal, own.nominal)
                )
                if not _same(value, needed):
                    raise ValueError(
                        f"The gears don't mesh as a {cls.__name__}: {f.name} of gear "
                        f"{number} is {value}, its mate needs {needed}."
                    )
            if not _same_shape(gear, own):
                warnings.warn(
                    f"Gear {number} was modified after it was made. The pair only "
                    "takes over its nominal parameters.",
                    stacklevel=2,
                )
        for name, value in parameters.items():
            setattr(pair, name, value)
        pair._unplaced_mesh()
        return pair

    @property
    def ratio(self) -> float:
        """Turns of gear 1 for one turn of gear 2: z2 / z1."""
        return self.number_of_teeth[1] / self.number_of_teeth[0]

    def mesh(self) -> GearMesh:
        """Generate the gears, with the calculated values of the pair.

        The result has `gear1`, `gear2` in their places, and `backlash`, which has the
        center distance and every view of the backlash. It is a result: changing it
        doesn't change the pair.
        """
        mesh = self._unplaced_mesh()
        self._place(mesh)
        return mesh

    def gears(self) -> tuple[PresetGear, PresetGear]:
        """Generate the gears in their places."""
        mesh = self.mesh()
        return mesh.gear1, mesh.gear2

    def build_parts(self, curve_options=None, surface_options=None) -> tuple:
        """Generate the gears and build them as build123d Parts, in their places."""
        return tuple(
            gear.build_part(
                curve_options=curve_options, surface_options=surface_options
            )
            for gear in self.gears()
        )

    def transverse_contact_ratio(self, w: float | None = None) -> float:
        """How many pairs of teeth are in contact on average, in one section.

        The overlap of helical and spiral teeth along the width is not included. See
        `GearMesh.transverse_contact_ratio`. `mesh()` has more about the contact.
        """
        return self.mesh().transverse_contact_ratio(w)

    def build_contact_curves(self, w: float | None = None):
        """Build the path of contact and the circles of the gears as build123d curves.

        In the places of the gears. A Compound with a labelled child for each curve, see
        `output.cad.contact_curves`.

        Parameters
        ----------
        w : float or None
            Position along the width of gear 1, 0 to 1. None: middle of the common
            width. Slightly below 0 or above 1 puts the curves next to the gears,
            easier to see.
        """
        # local import: build123d / OCP only when building
        from py_gearworks.output.cad import contact_curves

        return contact_curves(self.mesh(), w)

    @abstractmethod
    def _place(self, mesh: GearMesh) -> None:
        """Assign the placements of the two gears of a mesh."""

    @property
    def _thins_for_backlash(self) -> bool:
        """True if `backlash` is reached with thinner teeth."""
        return self.backlash is not None

    def _unplaced_mesh(self) -> GearMesh:
        thinning = 0.0
        if self._thins_for_backlash:
            with warnings.catch_warnings():
                # the final mesh repeats them if they still hold
                warnings.simplefilter("ignore")
                draft = self._mesh_with(0.0).backlash
            target = draft.to_circumferential(self.backlash_type, self.backlash)
            thinning = draft.thinning_for(target) / 2
        return self._mesh_with(thinning)

    def _mesh_with(self, extra_thinning: float) -> GearMesh:
        """Mesh of the gears, each with this much thinning added."""
        return self.MESH(*self._make_gears(extra_thinning))

    @classmethod
    def _read_nominals(cls, nominal1, nominal2) -> dict[str, Any]:
        """Pair parameters from the nominal parameters of two gears.

        Where the pair has one value for both, it is taken from gear 1. `from_gears`
        checks that gear 2 agrees.
        """
        return {
            name: (getattr(nominal1, name), getattr(nominal2, name))
            for name in cls._per_gear_names()
        } | {name: getattr(nominal1, name) for name in cls.SHARED + cls.OPPOSITE}


def _same(a, b) -> bool:
    """Compare parameters or nested dataclasses, with a tolerance for floats."""
    if is_dataclass(a):
        return type(a) is type(b) and all(
            _same(getattr(a, f.name), getattr(b, f.name)) for f in fields(a)
        )
    if isinstance(a, tuple | list) and isinstance(b, tuple | list):
        return len(a) == len(b) and all(map(_same, a, b))
    if isinstance(a, Real) and isinstance(b, Real):
        return bool(np.isclose(a, b, rtol=1e-9, atol=1e-9))
    return bool(np.all(a == b))


def _same_shape(gear: Gear, other: Gear) -> bool:
    """Compare base sections, sizes and what the width laws vary.

    Can't see a width function that was replaced by another one.
    """
    stacks = [
        {path: len(funcs) for path, funcs in getattr(g.width_law, "vary", {}).items()}
        for g in (gear, other)
    ]
    return (
        type(gear.width_law) is type(other.width_law)
        and stacks[0] == stacks[1]
        and _same(gear.section, other.section)
        and _same(gear.scale, other.scale)
    )
