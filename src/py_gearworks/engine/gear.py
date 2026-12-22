"""Gear: a base GearSection swept along the face width by a WidthLaw."""

from collections.abc import Callable
from dataclasses import dataclass, field, replace
from typing import Protocol

import numpy as np

import py_gearworks.curves as crv
from py_gearworks.defs import DELTA
from py_gearworks.engine.domain import Placement
from py_gearworks.engine.profile import GearProfile
from py_gearworks.engine.section import GearSection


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


def update_path(obj, path: str, func: Callable):
    """Copy of nested dataclass obj, with func applied to the field at a dotted path."""
    name, _, rest = path.partition(".")
    value = getattr(obj, name)
    new_value = update_path(value, rest, func) if rest else func(value)
    return replace(obj, **{name: new_value})


@dataclass
class OverlayLaw(WidthLaw):
    """Varies section parameters by path, e.g. "placement.z": Offset_WF(func).

    Each function receives the value found in the section passed to section_at().
    """

    vary: dict[str, WidthFunc]

    def __post_init__(self):
        for path in self.vary:
            if (path + ".").startswith(
                ("domain.bend.", "domain.range.", "domain.closure.")
            ):
                raise ValueError(f"'{path}' is fixed for the whole gear.")
            if path.startswith("placement") and path not in (
                "placement.yaw",
                "placement.z",
            ):
                raise ValueError(
                    f"'{path}' can't vary along the width, only placement.yaw and .z."
                )

    def section_at(self, section: GearSection, w: float) -> GearSection:
        for path, func in self.vary.items():
            section = update_path(section, path, lambda base, f=func: f(w, base))
        return section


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
        Includes the face width, at unit module (b / scale).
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

    def profile_at(self, w: float) -> GearProfile:
        """Profile of the reference tooth at w, in world coordinates."""
        return self.section_at(w).profile().transformed(self.transform())

    def boundary_at(self, w: float) -> list[crv.CurveChain]:
        """Return the closed outline at w, in world coordinates."""
        loops = self.section_at(w).boundary()
        return [loop.transformed(self.transform()) for loop in loops]
