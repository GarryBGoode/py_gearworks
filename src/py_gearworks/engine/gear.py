"""Gear: a base GearSection swept along the face width by a WidthLaw."""

import types
import typing
from collections.abc import Callable, Iterable
from dataclasses import dataclass, field, fields, is_dataclass, replace
from typing import Generic, Protocol, TypeVar

import numpy as np

import py_gearworks.curves as crv
from py_gearworks.defs import DELTA, PI
from py_gearworks.engine.domain import Placement
from py_gearworks.engine.flanks import InvoluteToothSide, InvoluteUndercutToothSide
from py_gearworks.engine.profile import GearProfile
from py_gearworks.engine.section import GearSection
from py_gearworks.gearmath.contact import base_circle_height

C = TypeVar("C")


class WidthFunc(Protocol):
    """How one section parameter varies along the width parameter w in [0, 1].

    Receives the base value of the parameter and returns the value at w. What to do
    with the base is up to the function. The common cases are a plain function of w
    wrapped in Offset_WF, Gain_WF or Override_WF.
    """

    def __call__(self, w: float, base: float) -> float:
        """Return the parameter value at w."""
        ...


@dataclass(frozen=True)
class Offset_WF(WidthFunc):
    """Adds to the base value: base + func(w)."""

    func: Callable[[float], float]

    def __call__(self, w: float, base: float) -> float:
        return base + self.func(w)


@dataclass(frozen=True)
class Gain_WF(WidthFunc):
    """Multiplies the base value: base * func(w). No effect on base 0."""

    func: Callable[[float], float]

    def __call__(self, w: float, base: float) -> float:
        return base * self.func(w)


@dataclass(frozen=True)
class Override_WF(WidthFunc):
    """Ignores the base value: func(w)."""

    func: Callable[[float], float]

    def __call__(self, w: float, base: float) -> float:
        return self.func(w)


class WidthLaw(Protocol):
    """How the section changes along the face width."""

    def section_at(self, section: GearSection, w: float) -> GearSection:
        """Return the section at w, derived from the base section."""
        ...

    def validate(self, section: GearSection) -> None:
        """Raise if the law can't be applied to this base section. Called by Gear."""
        return None


def _is_float_type(hint) -> bool:
    """Return True for float, or a union (X | Y, Optional) that includes float."""
    if hint is float:
        return True
    if typing.get_origin(hint) in (typing.Union, types.UnionType):
        return float in typing.get_args(hint)
    return False


def check_path(obj, path: str) -> None:
    """Raise if a dotted path doesn't lead through dataclasses to a float field.

    ValueError if the path doesn't resolve, NotImplementedError if the leaf is not
    declared as float (integer, boolean or object parameters can't vary).
    """
    *parents, leaf = path.split(".")
    for i, name in enumerate([*parents, leaf]):
        where = ".".join(path.split(".")[:i]) or "the section"
        if not is_dataclass(obj) or name not in {f.name for f in fields(obj)}:
            raise ValueError(
                f"'{path}': {where} ({type(obj).__name__}) has no field '{name}'."
            )
        if name == leaf:
            break
        obj = getattr(obj, name)
    try:
        hint = typing.get_type_hints(type(obj))[leaf]
    except (NameError, TypeError, KeyError):
        # unresolvable annotation: go by the value
        value = getattr(obj, leaf)
        hint = float if isinstance(value, float) else type(value)
    if not _is_float_type(hint):
        raise NotImplementedError(
            f"'{path}' is not a float parameter ({hint}), it can't vary along the "
            "width for now."
        )


def update_path(obj, path: str, func: Callable):
    """Copy of nested dataclass obj, with func applied to the field at a dotted path."""
    name, _, rest = path.partition(".")
    value = getattr(obj, name)
    new_value = update_path(value, rest, func) if rest else func(value)
    return replace(obj, **{name: new_value})


def as_stack(funcs: WidthFunc | tuple[WidthFunc, ...]) -> tuple[WidthFunc, ...]:
    """Return a WidthFunc, or a tuple or list of them, as a tuple."""
    stack = tuple(funcs) if isinstance(funcs, (tuple, list)) else (funcs,)
    for func in stack:
        if not callable(func):
            raise TypeError(f"A width function has to be callable, got {func!r}.")
    return stack


def apply_stack(stack: tuple[WidthFunc, ...], w: float, base: float) -> float:
    """Apply the width functions of one path in order: f2(w, f1(w, base))."""
    for func in stack:
        base = func(w, base)
    return base


def merge_stations(*stations: Iterable[float]) -> tuple[float, ...]:
    """Sorted union of station sequences, each value once.

    Only exact repeats are dropped (typically the ends, 0.0 and 1.0, that most laws
    share). Close values are kept, and the range is not checked: [0, 1] is a
    convention.
    """
    return tuple(sorted({float(w) for seq in stations for w in seq}))


@dataclass
class OverlayLaw(WidthLaw):
    """Varies section parameters by path, e.g. "placement.z": Offset_WF(func).

    Each path holds a stack of width functions, applied in order: the first receives
    the value found in the section passed to section_at(), each next one the result
    of the one before. A single function or a tuple of them can be given; `vary`
    holds tuples after construction.

    Laws are composed with `+`, which joins the stacks of shared paths (the left
    operand's functions first) instead of overwriting them. Offsets commute, so the
    order only matters once gains or overrides are mixed in. Neither operand is
    changed.

    `stations` are the width parameters where the law changes sharply (a herringbone
    apex), and the ends, by convention 0 and 1. They are not the slices of the surface
    fit. Any sequence of floats can be given; `+` merges them (`merge_stations`).

    Paths fixed for the whole gear are rejected when the law is built; that the rest
    resolve to float fields is checked against the base section (`validate()`), when
    the Gear is built, since generator and mod fields depend on the actual objects.

    Examples
    --------
    >>> extrusion = OverlayLaw({"placement.z": Offset_WF(lambda w: 2 * w)})
    >>> anchor = OverlayLaw({"placement.z": Offset_WF(lambda w: -1.0)})
    >>> law = extrusion + anchor
    >>> len(law.vary["placement.z"])
    2
    """

    vary: dict[str, WidthFunc | tuple[WidthFunc, ...]]
    stations: tuple[float, ...] = (0.0, 1.0)

    def __post_init__(self):
        self.vary = {path: as_stack(funcs) for path, funcs in self.vary.items()}
        self.stations = merge_stations(self.stations)
        self.check_forbidden()

    def __add__(self, other: "OverlayLaw") -> "OverlayLaw":
        if not isinstance(other, OverlayLaw):
            return NotImplemented
        vary = dict(self.vary)
        for path, stack in other.vary.items():
            vary[path] = as_stack(vary.get(path, ())) + as_stack(stack)
        return OverlayLaw(vary, merge_stations(self.stations, other.stations))

    def check_forbidden(self) -> None:
        """Raise if any path is forbidden for overlay laws.

        Some paths are forbidden because it has to be constant for the whole gear, e.g.
        the curvature (tooth count), or the type of closure. Others would break
        rotational symmetry, e.g. x and y displacements.
        """
        for path in self.vary:
            if (path + ".").startswith(
                ("domain.bend.", "domain.range.", "domain.closure.")
            ):
                raise ValueError(f"'{path}' is fixed for the whole gear.")
            if path.startswith("placement") and path not in (
                "placement.yaw",
                "placement.z",
                "placement.y",  # helical rack, otherwise shouldn't be used
            ):
                raise ValueError(
                    f"'{path}' can't vary along the width, only placement.yaw, .z, and .y."
                )

    def validate(self, section: GearSection) -> None:
        """Raise if a path doesn't lead to a float field of the section."""
        for path in self.vary:
            check_path(section, path)

    def section_at(self, section: GearSection, w: float) -> GearSection:
        for path, funcs in self.vary.items():
            stack = as_stack(funcs)
            section = update_path(
                section, path, lambda base, s=stack: apply_stack(s, w, base)
            )
        return section

    def add_widthfunc(self, path: str, func: WidthFunc | tuple[WidthFunc, ...]) -> None:
        """Append width functions to the stack of a path, in place."""
        self.vary[path] = as_stack(self.vary.get(path, ())) + as_stack(func)
        self.check_forbidden()


def straight_extrusion(width: float) -> OverlayLaw:
    """Width law of a plain extrusion: placement.z from 0 to width (unit module)."""
    return OverlayLaw({"placement.z": Offset_WF(lambda w: w * width)})


@dataclass(frozen=True)
class GearCircles(Generic[C]):
    """Reference circles of a gear in one section. Straight lines for a rack.

    Curves of this package from `Gear.circles`, build123d edges from `build_circles`.
    """

    tip: C
    """Where the teeth end (addendum circle). The inner one on a ring.

    Of the finished profile, so it is below the nominal addendum on pointed teeth.
    """
    pitch: C
    """The reference pitch circle, with a radius of module * number of teeth / 2."""
    root: C
    """Bottom of the tooth gaps (dedendum circle), of the finished profile."""
    outside: C
    """Where the body of the gear ends, on the other side of the teeth than the tip.

    The outer circle of a ring, the back of a rack. On a bevel gear the edge between the
    flat and the spherical part of the end face. Other gears have no edge there: it is
    a circle inside the root, only used for sectors.
    """
    base: C | None
    """Where the involutes start. None for other tooth forms, and for racks."""


@dataclass
class Gear:
    """A 3D gear: a base GearSection swept along the width by a WidthLaw.

    `section_at` returns a section in the gear frame (unit module), the curve queries
    return world coordinates: gear frame scaled by `scale`, then moved by `placement`.

    Attributes
    ----------
    section : GearSection
        Base section, the one the width law modifies. Its center frame is the gear
        frame, so its placement has to be identity and its scale 1.
    width_law : WidthLaw
        Includes the face width, at unit module (b / scale). A plain extrusion is
        `straight_extrusion(b / scale)`.
    scale : float
        Size of the gear, i.e. the module.
    placement : Placement
        Position of the gear in the world.
    """

    section: GearSection
    width_law: WidthLaw
    scale: float = 1.0
    placement: Placement = field(default_factory=Placement)

    def __post_init__(self):
        self.check_base_section()
        self.width_law.validate(self.section)

    def check_base_section(self) -> None:
        """Raise ValueError if the base section is placed or scaled."""
        placement = self.section.placement
        if not np.allclose(placement.affine_matrix, np.eye(4), rtol=0, atol=DELTA):
            raise ValueError(
                f"The base section defines the gear frame, its placement has to be "
                f"identity, got {placement}. Place the whole gear with "
                "Gear.placement, or move sections along the width with the width law."
            )
        if abs(self.section.scale - 1) > DELTA:
            raise ValueError(
                f"The base section defines the gear frame, its scale has to be 1, got "
                f"{self.section.scale}. Use Gear.scale for the size of the gear."
            )

    def transform(self) -> crv.AffineTransform:
        """Return the transform from gear frame to world frame."""
        return self.placement.to_affine_transform() @ crv.AffineTransform.scaling(
            self.scale
        )

    def section_at(self, w: float) -> GearSection:
        """Section at width parameter w in [0, 1], in the gear frame."""
        self.check_base_section()  # the section may have been changed since
        return self.width_law.section_at(self.section, w)

    @property
    def reference_w(self) -> float:
        """Width parameter used by the methods below if none is given."""
        return 0.0

    @property
    def center(self) -> np.ndarray:
        """Position of the gear in the world, the origin of the gear frame."""
        return self.placement.translation

    @property
    def pitch_angle(self) -> float:
        """Angle between neighbouring teeth, positive. 0 for a rack."""
        return abs(self.section.domain.bend.pitch_angle)

    def pitch_radius(self, w: float | None = None) -> float:
        """Radius of the reference pitch circle at w, real length.

        Positive, for rings too, and infinite for a rack. w None: `reference_w`.
        """
        return self._radius(self._section_or_reference(w), 0.0)

    def tip_radius(self, w: float | None = None) -> float:
        """Radius where the teeth end at w, real length. The inner radius of a ring.

        Measured on the finished profile, so a pointed or reduced tip counts, and at an
        end face an end chamfer too. Infinite for a rack. w None: `reference_w`.
        """
        section = self._section_or_reference(w)
        return self._radius(section, section.heights().h_tip)

    def root_radius(self, w: float | None = None) -> float:
        """Radius at the bottom of the tooth gaps at w, real length.

        Measured on the finished profile. For a ring it is larger than the tip radius.
        Infinite for a rack. w None: `reference_w`.
        """
        section = self._section_or_reference(w)
        return self._radius(section, section.heights().h_root)

    def center_placement(self, w: float | None = None) -> Placement:
        """Where the center of the section at w is in the world.

        It turns with the teeth: x points to the middle of tooth 0 at w. For a bevel
        gear this is the center of the pitch circle, which is not on the flat end face,
        see `face_placement`. w None: `reference_w`.
        """
        placement = self._section_or_reference(w).placement
        x, y, z = placement.translation * self.scale
        return self.placement * replace(placement, x=x, y=y, z=z)

    def face_placement(self, w: float | None = None) -> Placement:
        """`center_placement`, moved along the axis onto the flat face of the gear.

        The flat part of a bevel gear's end, inside the outside line h_o. The same as
        `center_placement` for all other gears. w None: `reference_w`.
        """
        section = self._section_or_reference(w)
        domain = section.domain
        center = self.center_placement(w)
        if domain.gamma == 0 or domain.bend.kappa == 0:
            return center
        z = domain.h_circle_unit(domain.h_limits.h_o).center[2]
        return center * Placement(z=float(z * section.scale * self.scale))

    def _section_or_reference(self, w: float | None) -> GearSection:
        return self.section_at(self.reference_w if w is None else w)

    def _radius(self, section: GearSection, h: float) -> float:
        """Distance of height h from the gear axis, real length."""
        return float(section.domain.axis_distance(h) * section.scale * self.scale)

    def profile_at(self, w: float) -> GearProfile:
        """Profile of the reference tooth at w, in world coordinates."""
        return self.section_at(w).profile().transformed(self.transform())

    def height_curve_at(self, h: float, w: float) -> crv.Curve:
        """Line of constant height h over the pitch curve at w, in world coordinates.

        A full circle, from the middle of tooth 0. On a rack a straight line along its
        teeth.
        """
        section = self.section_at(w)
        domain = section.domain
        if domain.bend.kappa == 0:
            ends = np.array([domain.range.start, domain.range.end]) * PI
            p0, p1 = (domain.hpv_to_xyz_unit(np.array([h, p, 0.0])) for p in ends)
            curve = domain.h_curve_unit(p0, p1)
        else:
            curve = domain.h_circle_unit(h)
        to_center = domain.bend.transform_to_center().to_affine_transform()
        return curve.transformed(self.transform() @ section.transform() @ to_center)

    def circles(self, w: float | None = None) -> GearCircles[crv.ArcCurve]:
        """Tip, pitch, root, outside and base circle at w, in world coordinates.

        Each one has a `radius` and a `center`. On a rack they are LineCurves.

        Parameters
        ----------
        w : float or None
            Position along the width, 0 at the bottom, 1 at the top. None:
            `reference_w`. Slightly below 0 or above 1 puts them next to the gear.
        """
        w = self.reference_w if w is None else w
        section = self.section_at(w)
        domain, side, heights = section.domain, section.primary_side, section.heights()
        involute = isinstance(side, InvoluteToothSide | InvoluteUndercutToothSide)
        base = None
        if involute and domain.bend.kappa != 0:
            height = base_circle_height(domain.r, domain.gamma, side.pressure_angle)
            base = self.height_curve_at(height, w)
        return GearCircles(
            tip=self.height_curve_at(heights.h_tip, w),
            pitch=self.height_curve_at(0.0, w),
            root=self.height_curve_at(heights.h_root, w),
            outside=self.height_curve_at(domain.h_limits.h_o, w),
            base=base,
        )

    def boundary_at(self, w: float) -> list[crv.CurveChain]:
        """Return the closed outline at w, in world coordinates."""
        loops = self.section_at(w).boundary()
        return [loop.transformed(self.transform()) for loop in loops]
