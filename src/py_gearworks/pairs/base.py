"""Shared parts of pairs and planetary sets: base classes, parameters per gear."""

import inspect
import warnings
from abc import ABC, abstractmethod
from collections.abc import Sequence
from dataclasses import KW_ONLY, dataclass, field, fields, is_dataclass, replace
from numbers import Real
from typing import Any, ClassVar, Generic, Literal, TypeVar

import numpy as np

from py_gearworks.defs import RIGHT
from py_gearworks.engine.domain import Placement
from py_gearworks.engine.gear import Gear
from py_gearworks.mesh import GearMesh
from py_gearworks.presets.common import PresetGear

T = TypeVar("T")

BacklashType = Literal[
    "coefficient",  # arc on the operating pitch circles, in modules
    "circumferential",  # the same arc, real length
    "along_line_of_action",  # gap between the inactive flanks, transverse, real length
    "normal",  # the same gap perpendicular to the teeth (feeler gauge), real length
    "angle1",  # play of gear 1 while gear 2 is held, radians
    "angle2",  # play of gear 2 while gear 1 is held, radians
]
"""What the `backlash` of a pair or planetary set measures.

Always the total play, from touching on one side of the teeth to touching on the other.
"along_line_of_action" and "normal" are for involute teeth only. "angle1" and "angle2"
are for pairs only, and not for the rack of a rack pair, which doesn't turn.
"""

_NO_DEFAULT: Any = object()

DEFAULT_BACKLASH = 0.1
"""Default backlash of the pairs, circumferential, in modules."""


class PerGear(Generic[T]):
    """Dataclass field with one value for each gear of a pair or planetary set.

    Set it to one value for all gears, or to one for each: two on a pair, three on a set
    (sun, planet, ring). It is always read as a list, so the value of one gear can be
    changed too: ``pair.targets.profile_shift[0] = 0.3``.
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

    They are the inputs of a pair or a set, its `targets`. Any of them can be changed at
    any time. They are checked when the gears are generated, not when they are set,
    because others may have to change too.

    Every parameter is described at its definition. Some take one value for all gears,
    or one for each, see `PerGear`. The others are shared. Lengths are module
    coefficients, unless the description says that they are real lengths.
    """

    number_of_teeth: PerGear[int] = PerGear()
    """Whole numbers, at least 1. One value for all gears, or one for each."""
    module: float = 1.0
    """Size of the teeth, a real length.

    All gears have the same one. The normal module for helical teeth, the transverse one
    at the large end for bevel gears.
    """
    width: PerGear[float] = PerGear(1.0)
    """Face width, a real length (not a module coefficient).

    One value for all gears, or one for each.
    """
    _: KW_ONLY
    addendum_coefficient: PerGear[float] = PerGear(1.0)
    """Tooth height above the pitch circle, before any profile shift.

    Module coefficient. One value for all gears, or one for each.
    """
    dedendum_coefficient: PerGear[float] = PerGear(1.2)
    """Tooth depth below the pitch circle, before any profile shift.

    Module coefficient. One value for all gears, or one for each.
    """
    thinning: PerGear[float] = PerGear(0.0)
    """Arc length on the pitch circle taken off each side of the teeth, for backlash.

    Module coefficient: the half thickness is pi / 4 - thinning. Negative makes the
    teeth thicker. The sides cross lower on thinner teeth, so pointed teeth get shorter
    too. One value for all gears, or one for each.
    """
    tip_fillet: PerGear[float] = PerGear(0.0)
    """Fillet radius at the tip corners, 0 for none.

    Module coefficient. One value for all gears, or one for each.
    """
    tip_chamfer: PerGear[float] = PerGear(0.0)
    """Chamfer length at the tip corners, 0 for none.

    Module coefficient. Not together with tip_fillet. One value for all gears, or one
    for each.
    """
    tip_reduction: PerGear[float] = PerGear(0.1)
    """Lowers the tip of pointed teeth this much below where the sides cross.

    Module coefficient. Negative values do nothing, with a warning. One value for all
    gears, or one for each.
    """
    crowning: PerGear[float] = PerGear(0.0)
    """Lead crowning: how much each flank recedes at both ends of the width.

    Measured along its normal. Module coefficient. One value for all gears, or one for
    each.
    """
    backlash: float | None = DEFAULT_BACKLASH
    """The backlash to reach, `backlash_type` says what it measures.

    None: what the other parameters give. The backlash is reached with thinner teeth, on
    top of `thinning`. Involute pairs change the center distance instead, if their
    `center_distance` is None.
    """
    backlash_type: BacklashType = "coefficient"
    """What `backlash` measures, and its unit: see `BacklashType` for the choices.

    The default is an arc in modules: for a real length use "circumferential",
    "along_line_of_action" or "normal".
    """
    placement: Placement = Placement()
    """Position and orientation of the first gear.

    The others are placed relative to it. For a rack pair, see `fixed`.
    """
    direction: np.ndarray = field(default_factory=RIGHT.copy)
    """Where the second gear is, seen from the first one.

    Shape (3,), in world coordinates, any length. It points from the center of the first
    gear to the center of the second one. For bevel gears it points to the pitch point,
    for a planetary set to the first planet.
    """

    GEARS: ClassVar[tuple[type[PresetGear], ...]]
    """Preset classes of the gears."""
    SHARED: ClassVar[tuple[str, ...]] = ("module",)
    """Gear parameters with the same value on all gears."""
    OPPOSITE: ClassVar[tuple[str, ...]] = ()
    """Gear parameters given for the first gear, the others have the opposite sign."""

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

    @abstractmethod
    def _placed_mesh(self):
        """Generate the gears in their places."""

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
class PairTargets(GearParameters):
    """The inputs of a pair of gears, and how the gears are generated from them.

    If the center distance is not free, `backlash` is reached with thinner teeth, by the
    same amount on both gears and on top of `thinning`.

    See Also
    --------
    GearParameters : The other attributes.
    """

    _: KW_ONLY
    bias: float = 0.0
    """Where gear 2 is within the backlash, -1 to 1.

    0 is the middle, 1 and -1 touch the teeth of gear 1 after turning in the positive or
    negative direction.
    """

    MESH: ClassVar[type[GearMesh]]

    @classmethod
    def _from_gears(
        cls,
        gear1: PresetGear,
        gear2: PresetGear,
        parameters: dict[str, Any],
        pair_name: str,
    ):
        """Read the inputs from two gears, see `GearPair.from_gears`."""
        gears = (gear1, gear2)
        for gear, expected in zip(gears, cls.GEARS, strict=True):
            if type(gear) is not expected:
                raise TypeError(
                    f"A {pair_name} is made from a {cls.GEARS[0].__name__} and a "
                    f"{cls.GEARS[1].__name__}, got a {type(gear).__name__} instead of "
                    f"a {expected.__name__}. The classes in py_gearworks.mesh work "
                    "with any gear."
                )
        nominals = (gear1.nominal, gear2.nominal)
        targets = cls(
            **cls._read_nominals(*nominals), placement=gear1.placement, backlash=None
        )
        for number, (gear, own) in enumerate(
            zip(gears, targets._make_gears(), strict=True), start=1
        ):
            for f in fields(own.nominal):
                value, needed = (
                    getattr(nominal, f.name) for nominal in (gear.nominal, own.nominal)
                )
                if not _same(value, needed):
                    raise ValueError(
                        f"The gears don't mesh as a {pair_name}: {f.name} of gear "
                        f"{number} is {value}, its mate needs {needed}."
                    )
            if not _same_shape(gear, own):
                warnings.warn(
                    f"Gear {number} was modified after it was made. The pair only "
                    "takes over its nominal parameters.",
                    stacklevel=3,
                )
        for name, value in parameters.items():
            setattr(targets, name, value)
        return targets

    def _placed_mesh(self) -> GearMesh:
        """Generate the gears in their places."""
        mesh = self._unplaced_mesh()
        self._place(mesh)
        return mesh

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
