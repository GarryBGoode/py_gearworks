"""Shared parts of pairs and planetary sets: base classes, parameters per gear."""

import copy
import inspect
import warnings
from abc import ABC, abstractmethod
from collections.abc import Sequence
from dataclasses import KW_ONLY, dataclass, field, fields, is_dataclass, replace
from numbers import Real
from typing import Any, ClassVar, Generic, Literal, Self, TypeVar

import numpy as np

from py_gearworks.defs import RIGHT
from py_gearworks.engine.domain import Placement
from py_gearworks.engine.gear import Gear
from py_gearworks.mesh import Backlash, GearMesh
from py_gearworks.mesh.base import placement_after_turn
from py_gearworks.presets.common import PresetGear

T = TypeVar("T")

BacklashType = Literal[
    "coefficient",  # arc on the operating pitch circles, module coefficient
    "circumferential",  # the same arc in mm, transverse
    "along_line_of_action",  # gap between the inactive flanks in mm, transverse
    "normal",  # the same gap perpendicular to the teeth (feeler gauge) in mm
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

DEFAULT_THINNING = DEFAULT_BACKLASH / 4
"""Default thinning of cylindrical involute pairs, module coefficient.

It gives DEFAULT_BACKLASH at the nominal center distance: both sides of the teeth are
thinner by this much, on both gears.
"""

THICKNESS_TOLERANCE = 1e-6
"""Differences in tooth thickness that count as none, module coefficient."""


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
    or one for each, see `PerGear`. The others are shared. Lengths are in mm or module
    coefficients, which are multiplied by the module. The descriptions say which.
    """

    number_of_teeth: PerGear[int] = PerGear()
    """Whole numbers, at least 1. One value for all gears, or one for each."""
    module: float = 1.0
    """Size of the teeth: the module, in mm.

    All gears have the same one. The normal module for helical teeth, the transverse one
    at the large end for bevel gears. Inputs that are module coefficients are multiplied
    by it: 0.1 at module 2 is 0.2 mm.
    """
    width: PerGear[float] = PerGear(1.0)
    """Face width in mm, not a module coefficient.

    Along the pitch cone for bevel gears. One value for all gears, or one for each.
    """
    _: KW_ONLY
    addendum_coefficient: PerGear[float] = PerGear(1.0)
    """Tooth height above the pitch circle, module coefficient.

    Before any profile shift. One value for all gears, or one for each.
    """
    dedendum_coefficient: PerGear[float] = PerGear(1.2)
    """Tooth depth below the pitch circle, module coefficient.

    Before any profile shift. One value for all gears, or one for each.
    """
    thinning: PerGear[float | None] = PerGear(None)
    """Arc taken off each side of the teeth for backlash, module coefficient.

    None: calculated if `backlash` needs it, otherwise 0. Several gears with None get
    the same where that is possible. It is never negative then. A number is kept as it
    is, 0 too.

    Measured on the pitch circle: the half thickness is pi / 4 - thinning, in modules.
    On helical teeth the number is the same in the normal section (normal module) and in
    the transverse section (transverse module). Negative makes the teeth thicker. The
    sides cross lower on thinner teeth, so pointed teeth get shorter too. One value for
    all gears, or one for each.
    """
    tip_fillet: PerGear[float] = PerGear(0.0)
    """Fillet radius at the tip corners, module coefficient. 0 for none.

    One value for all gears, or one for each.
    """
    tip_chamfer: PerGear[float] = PerGear(0.0)
    """Chamfer length at the tip corners, module coefficient. 0 for none.

    Measured along each side of the corner. Not together with tip_fillet. One value for
    all gears, or one for each.
    """
    tip_reduction: PerGear[float] = PerGear(0.1)
    """Lowers the tip of pointed teeth, module coefficient.

    It ends up this much below where the sides cross. Negative values do nothing, with a
    warning. One value for all gears, or one for each.
    """
    crowning: PerGear[float] = PerGear(0.0)
    """How much the flanks recede at both ends of the width, module coefficient.

    Lead crowning, measured along the normal of each flank. One value for all gears, or
    one for each.
    """
    backlash: float | None = DEFAULT_BACKLASH
    """The backlash to reach. `backlash_type` sets the unit: module coefficient, mm...

    None: what the other parameters give. Otherwise it is reached with thinner teeth, on
    the gears with `thinning` None.
    """
    backlash_type: BacklashType = "coefficient"
    """What `backlash` measures: a module coefficient, mm or radians.

    Always the total play, from touching on one side of the teeth to touching on the
    other.

    - "coefficient": arc on the operating pitch circles, module coefficient. 0.1 at
      module 2 is 0.2 mm, in the normal section of helical teeth.
    - "circumferential": the same arc in mm, in the transverse section.
    - "along_line_of_action": gap between the inactive flanks in mm, in the transverse
      section. Involute teeth only.
    - "normal": the same gap in mm, perpendicular to the teeth, as a feeler gauge
      measures it. Involute teeth only.
    - "angle1": how far gear 1 can turn while gear 2 is held, radians. Pairs only.
    - "angle2": how far gear 2 can turn while gear 1 is held, radians. Pairs only, and
      not for a rack.
    """
    placement: Placement = Placement()
    """Position (mm) and orientation (radians) of the first gear.

    The others are placed relative to it. For a rack pair, see `placed`.
    """
    direction: np.ndarray = field(default_factory=RIGHT.copy)
    """Where the second gear is, seen from the first one.

    Shape (3,), in world coordinates, any length. It points from the center of the first
    gear to the center of the second one. For bevel gears it points to the pitch point,
    for a planetary set to the first planet.
    """
    turn: float = 0.0
    """How far the gears have turned from `placement`, in tooth pitches.

    Every gear by the same number of teeth, around its own axis. The axes stand still,
    in a planetary set that is the carrier. The first gear turns towards its +p for
    positive values: anti-clockwise, seen from +Z. A rack moves along its teeth. See
    `turned` of the pair or set for other parts that stand still.
    """

    GEARS: ClassVar[tuple[type[PresetGear], ...]]
    """Preset classes of the gears."""
    SHARED: ClassVar[tuple[str, ...]] = ("module",)
    """Gear parameters with the same value on all gears."""
    OPPOSITE: ClassVar[tuple[str, ...]] = ()
    """Gear parameters given for the first gear, the others have the opposite sign."""
    CALCULATED: ClassVar[tuple[str, ...]] = ("thinning",)
    """Gear parameters that are calculated for the backlash where they are None."""

    def __setattr__(self, name: str, value):
        # a typo would be ignored silently otherwise
        if name not in self.__dataclass_fields__:
            raise AttributeError(f"{type(self).__name__} has no parameter '{name}'.")
        super().__setattr__(name, value)

    def __copy__(self):
        # with lists of its own
        return replace(self)

    @abstractmethod
    def _solved(self) -> Self:
        """Copy with numbers in place of the None in `CALCULATED`."""

    def _draft(self) -> Self:
        """Copy with 0 in place of the None in `CALCULATED`."""
        draft = copy.copy(self)
        for name in self.CALCULATED:
            setattr(draft, name, filled(getattr(self, name), 0.0))
        return draft

    def _unreachable(self, missing: float) -> ValueError:
        """Error for a backlash that the given parameters rule out.

        `missing` is the thinning it needs, the total for the two gears of a mesh.
        """
        change = "thinner" if missing > 0 else "thicker"
        ways = self._ways_out(missing)
        names = " or ".join(filter(None, (", ".join(ways[:-1]), ways[-1])))
        return ValueError(
            f"A backlash of {self.backlash:g} ({self.backlash_type}) doesn't fit the "
            f"other parameters: it needs {change} teeth, by {abs(missing):.4g} modules "
            "per side, the sum of two gears in mesh. Calculate another parameter by "
            f"setting it to None: {names}."
        )

    def _ways_out(self, missing: float) -> list[str]:
        """Parameters that can be set to None if the backlash can't be reached."""
        return ["thinning", "backlash"] if missing > 0 else ["backlash"]

    @abstractmethod
    def _placed_mesh(self):
        """Generate the gears in their places."""

    def _make_gears(self) -> tuple[PresetGear, ...]:
        """Generate the gears. Not with None in `CALCULATED`, see `_solved`."""
        return tuple(self._make_gear(i) for i in range(len(self.GEARS)))

    def _make_gear(self, i: int) -> PresetGear:
        """Generate gear i, counted from 0."""
        return self.GEARS[i](**self._gear_parameters(i))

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

    `backlash` is reached with thinner teeth, on the gears with `thinning` None.
    Involute pairs have other ways too.

    See Also
    --------
    GearParameters : The other attributes.
    """

    _: KW_ONLY
    bias: float = 0.0
    """Where gear 2 is within the backlash, -1 to 1.

    0 is the middle. With 1 the primary flanks of both gears touch, with -1 the
    secondary ones. The primary flank of an external tooth is its clockwise side, seen
    from +Z.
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
        mesh = self._solved()._unplaced_mesh()
        self._place(mesh)
        mesh.gear1.placement = placement_after_turn(mesh.gear1, self.turn)
        mesh.gear2.placement = placement_after_turn(mesh.gear2, -self.turn)
        return mesh

    @abstractmethod
    def _place(self, mesh: GearMesh) -> None:
        """Assign the placements of the two gears of a mesh."""

    def _unplaced_mesh(self) -> GearMesh:
        """Generate the gears, not in their places yet. See `_solved` for None."""
        return self.MESH(*self._make_gears())

    def _solved(self) -> Self:
        solved = self._draft()
        if self.backlash is None:
            return solved
        missing = self._missing_thinning()
        free = is_free(self.thinning)
        if missing < -THICKNESS_TOLERANCE:
            raise self._unreachable(missing)
        if any(free):
            share = max(missing, 0.0) / sum(free)
            solved.thinning = filled(self.thinning, share)
        elif missing > THICKNESS_TOLERANCE:
            raise self._unreachable(missing)
        return solved

    def _missing_thinning(self) -> float:
        """Thinning the backlash needs, with 0 in place of the None in `CALCULATED`.

        The total for the two gears, negative for thicker teeth.
        """
        draft = self._draft()
        with warnings.catch_warnings():
            # the final gears repeat them if they still hold
            warnings.simplefilter("ignore")
            backlash = draft._draft_backlash()
        return missing_thinning(backlash, self.backlash_type, self.backlash)

    def _draft_backlash(self) -> Backlash:
        """Backlash of the gears as they are, at the center distance of the pair."""
        return self._unplaced_mesh().backlash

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


def is_free(values) -> list[bool]:
    """Which values of a parameter are None. A single value counts as a list of one."""
    return [value is None for value in np.atleast_1d(np.array(values, dtype=object))]


def filled(values, calculated):
    """Parameter with the None replaced: by one number, or by one for each gear."""
    if not isinstance(values, list):
        return float(calculated) if values is None else values
    return [
        float(new) if value is None else value
        for value, new in zip(
            values, np.broadcast_to(calculated, len(values)), strict=True
        )
    ]


def missing_thinning(backlash: Backlash, backlash_type: str, value: float) -> float:
    """Thinning a mesh needs for a backlash, at its current center distance.

    The total for its two gears, module coefficient. Negative for thicker teeth.
    """
    return backlash.thinning_for(backlash.to_circumferential(backlash_type, value))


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
