"""GearStage: inputs in `targets`, everything else is a result. See REWORK_PLAN 2.5.

The pairs and the planetary sets are built on it. It connects things, and doesn't
calculate: that is in the targets (generating the gears) and in mesh/.
"""

import copy
import functools
import inspect
from abc import ABC, abstractmethod
from collections.abc import Callable, Sequence
from typing import (
    TYPE_CHECKING,
    Any,
    ClassVar,
    Concatenate,
    Generic,
    ParamSpec,
    Self,
    TypeVar,
)

import numpy as np

from py_gearworks.fit_defs import CurveFitOptions, SurfaceFitOptions
from py_gearworks.pairs.base import GearParameters, PairTargets
from py_gearworks.pairs.results import MeshResults
from py_gearworks.presets.common import PresetGear

P = ParamSpec("P")
S = TypeVar("S")
T = TypeVar("T")
TargetsT = TypeVar("TargetsT", bound=GearParameters)
PairTargetsT = TypeVar("PairTargetsT", bound=PairTargets)


def inputs_of(
    targets_class: Callable[P, T],
) -> Callable[[Callable[[S, T], None]], Callable[Concatenate[S, P], None]]:
    """Decorate the `__init__` of a stage, to give it the parameters of its targets.

    It gets the targets that were made from them. So the inputs are only defined in one
    place, and IDEs still show them. (They don't if the `__init__` is just assigned.)
    """

    def decorate(init: Callable[[S, T], None]) -> Callable[Concatenate[S, P], None]:
        @functools.wraps(init)
        def __init__(self: S, *args: P.args, **kwargs: P.kwargs) -> None:
            init(self, targets_class(*args, **kwargs))

        signature = inspect.signature(targets_class)
        own = inspect.Parameter("self", inspect.Parameter.POSITIONAL_ONLY)
        __init__.__signature__ = signature.replace(  # type: ignore[attr-defined]
            parameters=[own, *signature.parameters.values()]
        )
        return __init__

    return decorate


class GearStage(ABC, Generic[TargetsT]):
    """Gears that work together, with everything there is to know about them.

    `targets` has the inputs, which can be changed at any time. The rest are results.
    They follow the targets: reading one calculates it again if a target has changed.
    Errors come then too, not when a target is set, since others may have to change with
    it.
    """

    TARGETS: ClassVar[type]
    """Dataclass of the inputs."""

    LABELS: ClassVar[tuple[str, ...]]
    """Labels of the built parts by default."""

    AXES: ClassVar[str] = "axes"
    """Name for `turned` of what stands still if no gear does."""

    _targets: TargetsT
    _calculated: Any = None
    _calculated_for: TargetsT | None = None

    def __init__(self, targets: TargetsT):
        self.targets = targets
        # raises if the inputs don't fit together
        self._update()

    @property
    def targets(self) -> TargetsT:
        """The inputs, as they were given. They can be changed."""
        return self._targets

    @targets.setter
    def targets(self, value: TargetsT):
        if type(value) is not self.TARGETS:
            raise TypeError(
                f"The targets of a {type(self).__name__} are {self.TARGETS.__name__}, "
                f"got {type(value).__name__}."
            )
        self._targets = value

    @abstractmethod
    def gears(self) -> tuple:
        """Generate the gears in their places.

        New ones on every call: changing them doesn't change this object.
        """

    def turned(self, turn: float, fixed: str | None = None) -> Self:
        """Return a copy where the gears have turned further. They stay in mesh.

        Every gear turns by the same number of teeth. If a gear is `fixed`, everything
        moves around it: the whole stage is moved back by as much as that gear moved. A
        turn in the other direction brings all gears back.

        Parameters
        ----------
        turn : float
            How far the gears turn, in tooth pitches. Positive: the first gear turns
            towards its +p, anti-clockwise seen from +Z. Measured with standing axes, so
            with a fixed gear it is the motion relative to the axes or the carrier.
        fixed : str or None
            What stands still. None: the axes of the gears, in a planetary set the
            carrier. Otherwise the name of a gear: "gear1" or "gear2" in a pair,
            "pinion" or "rack" in a rack pair, "sun" or "ring" in a planetary set.

        Examples
        --------
        >>> from py_gearworks.pairs import SpurRackPair
        >>> pair = SpurRackPair((20, 10), module=2)
        >>> pinion, rack = pair.turned(1, fixed="rack").gears()
        >>> round(float(pinion.center[1]), 3)  # one tooth further along the rack
        -6.283
        """
        stage = copy.copy(self)
        targets = stage._targets
        targets.turn += turn
        if fixed in (None, self.AXES):
            return stage
        before = self._can_be_fixed()
        if fixed not in before:
            raise ValueError(
                f"fixed has to be None or one of {[self.AXES, *before]}, got {fixed!r}."
            )
        after = stage._can_be_fixed()
        back = before[fixed].placement * after[fixed].placement.invert()
        targets.placement = back * targets.placement
        targets.direction = back.rotation_matrix() @ np.asarray(targets.direction)
        return stage

    @abstractmethod
    def _can_be_fixed(self) -> dict[str, PresetGear]:
        """Gears that can stand still in `turned`, by name."""

    def build_parts(
        self,
        curve_options: CurveFitOptions | None = None,
        surface_options: SurfaceFitOptions | None = None,
        labels: Sequence[str] | None = None,
    ) -> tuple:
        """Build the gears as build123d Parts, in their places.

        Parameters
        ----------
        curve_options : CurveFitOptions or None
            Accuracy of the profile curves. None: the default fit, or a finer one if the
            profile changes along the width.
        surface_options : SurfaceFitOptions or None
            Accuracy of the tooth surfaces along the width. None: the default fit.
        labels : sequence of str or None
            Labels of the Parts, their names in viewers and in the paths of animations.
            One for each gear. None: ``("gear1", "gear2")``.
        """
        labels = self._part_labels(labels)
        return tuple(
            gear.build_part(
                curve_options=curve_options,
                surface_options=surface_options,
                label=label,
            )
            for gear, label in zip(self.gears(), labels, strict=True)
        )

    def _part_labels(self, labels: Sequence[str] | None) -> tuple[str, ...]:
        """Labels for `build_parts`: the given ones, or LABELS for None."""
        if labels is None:
            return self.LABELS
        # a single string would be taken apart into letters
        if isinstance(labels, str) or len(labels) != len(self.LABELS):
            raise ValueError(
                f"labels needs {len(self.LABELS)} strings, like the default "
                f"{self.LABELS}, got {labels!r}."
            )
        return tuple(labels)

    @property
    def _mesh(self) -> Any:
        """The gears in mesh for the current targets. Not to be changed or given out."""
        self._update()
        return self._calculated

    def _update(self) -> None:
        """Calculate again if a target has changed.

        Compares values: setting an item of a list can't be noticed in another way.
        """
        if self._calculated is None or not _same_targets(
            self._calculated_for, self._targets
        ):
            mesh = self._targets._placed_mesh()
            self._calculated = mesh
            self._calculated_for = copy.deepcopy(self._targets)

    @classmethod
    def _from_targets(cls, targets: TargetsT) -> Self:
        stage = cls.__new__(cls)
        stage.targets = targets
        return stage

    def __copy__(self) -> Self:
        # with targets of its own
        return self._from_targets(copy.deepcopy(self._targets))

    def __repr__(self) -> str:
        return f"{type(self).__name__}(targets={self._targets!r})"

    def __setattr__(self, name: str, value):
        if name != "targets" and not name.startswith("_"):
            raise AttributeError(self._no_attribute(name, "set"))
        super().__setattr__(name, value)

    if not TYPE_CHECKING:  # type checkers would accept any name

        def __getattr__(self, name: str):
            raise AttributeError(self._no_attribute(name, "read"))

    def _no_attribute(self, name: str, verb: str) -> str:
        kind = type(self).__name__
        if name in self.TARGETS.__dataclass_fields__:
            return f"'{name}' is an input of the {kind}, {verb} it as targets.{name}."
        if hasattr(type(self), name):
            return f"'{name}' is a result of the {kind}, it can't be set."
        return f"{kind} has no attribute '{name}'."


class GearPair(GearStage[PairTargetsT], MeshResults):
    """Two gears in mesh. The base of the pair classes.

    See Also
    --------
    GearStage : How targets and results work.
    MeshResults : The other results.
    """

    LABELS = ("gear1", "gear2")

    def gears(self) -> tuple[PresetGear, PresetGear]:
        """Generate the gears in their places.

        New ones on every call: changing them doesn't change this object.
        """
        mesh = self._targets._placed_mesh()
        return mesh.gear1, mesh.gear2

    def _can_be_fixed(self) -> dict[str, PresetGear]:
        gear1, gear2 = self.gears()
        return {"gear1": gear1, "gear2": gear2}

    @classmethod
    def from_gears(cls, gear1: PresetGear, gear2: PresetGear, **inputs) -> Self:
        """Make a pair with the parameters of two existing gears.

        The gears are only read, not changed or kept. The pair starts at the placement
        of gear 1, and with `backlash` None: the teeth stay as thick as they are.

        Parameters
        ----------
        gear1, gear2 : PresetGear
            Made by presets of the kind the pair generates. Only their nominal
            parameters are used, with a warning if a gear was modified since.
        **inputs
            Inputs to set after that, e.g. `direction`. To reach a `backlash` with
            thinner teeth, `thinning` has to be None too.
        """
        pair = cls._from_targets(
            cls.TARGETS._from_gears(gear1, gear2, inputs, cls.__name__)
        )
        pair._update()
        return pair

    @property
    def thinning(self) -> tuple[float, float]:
        """Thinning of the teeth of both gears, module coefficients.

        The one in `targets`, or what was calculated for None.
        """
        mesh = self._mesh
        return mesh.gear1.nominal.thinning, mesh.gear2.nominal.thinning


def _same_targets(a: GearParameters, b: GearParameters) -> bool:
    """Compare the values of all inputs, exactly."""
    if type(a) is not type(b):
        return False
    for value, other in zip(vars(a).values(), vars(b).values(), strict=True):
        if isinstance(value, np.ndarray) or isinstance(other, np.ndarray):
            if not np.array_equal(value, other):
                return False
        elif value != other:
            return False
    return True
