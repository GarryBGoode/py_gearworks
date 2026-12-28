"""Backlash of a gear pair: defined in one way, readable in all the others.

`Backlash` holds what is true for every tooth form. `InvoluteBacklash` adds what only
involutes can do: adjust the backlash with the center distance, and measure it along the
line of action.
"""

from dataclasses import dataclass, field
from typing import ClassVar

import numpy as np

import py_gearworks.gearmath.backlash as blm
from py_gearworks.engine.flanks import InvoluteToothSide, InvoluteUndercutToothSide
from py_gearworks.engine.gear import Gear


@dataclass
class Backlash:
    """Backlash of two gears at their reference center distance, for any tooth form.

    The basic quantity is the arc gap on the operating pitch circles, the ones that roll
    on each other. It comes from the tooth thickness alone here, so changing it needs
    thinner teeth, see `thinning_for`.

    Lengths are real lengths in the transverse section, half thicknesses are in modules.
    Negative backlash means that the teeth overlap.

    Attributes
    ----------
    module : float
        Transverse module.
    radius1, radius2 : float
        Reference pitch radii, float("inf") for a rack, negative for a ring.
    half_thickness1, half_thickness2 : float
        Half of the tooth thickness on the reference pitch circle, with profile shift
        and thinning included. pi / 4 is a standard tooth.

    Examples
    --------
    >>> backlash = Backlash(2.0, 20.0, 40.0, np.pi / 4 - 0.02, np.pi / 4 - 0.03)
    >>> round(backlash.circumferential, 6)
    0.2
    >>> round(backlash.angle1, 6)
    0.01
    """

    module: float
    radius1: float
    radius2: float
    half_thickness1: float
    half_thickness2: float

    TYPES: ClassVar[tuple[str, ...]] = (
        "circumferential",
        "coefficient",
        "angle1",
        "angle2",
    )
    """The ways to define a backlash, names of properties."""

    def __post_init__(self):
        if self.module <= 0:
            raise ValueError(f"module has to be positive: {self.module}.")
        if self.has_ring:
            pinion, ring = sorted((self.radius1, self.radius2), reverse=True)
            if pinion < 0 or np.isinf(pinion):
                raise ValueError("A ring only meshes with an external gear.")
            if pinion >= -ring:
                raise ValueError(
                    "The pinion has to be smaller than its ring, got pitch radii of "
                    f"{pinion} and {-ring}."
                )
        if np.isinf(self.radius1) and np.isinf(self.radius2):
            raise ValueError("Two racks don't make a gear pair.")

    @classmethod
    def from_gears(cls, gear1: Gear, gear2: Gear) -> "Backlash":
        """Read the backlash data of two gears, see `reference_half_thickness`."""
        return cls(**_pair_data(gear1, gear2))

    @property
    def has_rack(self) -> bool:
        """True if one of the gears is a rack."""
        return bool(np.isinf(self.radius1) or np.isinf(self.radius2))

    @property
    def has_ring(self) -> bool:
        """True if one of the gears is a ring, with internal teeth."""
        return self.radius1 < 0 or self.radius2 < 0

    @property
    def reference_center_distance(self) -> float:
        """Center distance where the reference pitch circles touch.

        For a rack, the distance from the gear center to the pitch line of the rack.
        """
        return abs(sum(r for r in (self.radius1, self.radius2) if np.isfinite(r)))

    @property
    def center_distance(self) -> float:
        """Center distance of the pair, the reference one."""
        return self.reference_center_distance

    @property
    def operating_module(self) -> float:
        """Tooth pitch on the operating pitch circles over pi."""
        return self.module

    @property
    def circumferential(self) -> float:
        """Arc gap on the operating pitch circles. For a rack, how far it can travel."""
        return blm.circumferential_backlash(
            self.module, self.half_thickness1, self.half_thickness2
        )

    @property
    def coefficient(self) -> float:
        """Circumferential backlash in modules.

        The same number in the normal section of helical teeth, with the normal module.
        """
        return self.circumferential / self.module

    @property
    def angle1(self) -> float:
        """Angle gear 1 can turn while gear 2 is held. 0 for a rack."""
        return self.circumferential / self._operating_radius(self.radius1)

    @property
    def angle2(self) -> float:
        """Angle gear 2 can turn while gear 1 is held. 0 for a rack."""
        return self.circumferential / self._operating_radius(self.radius2)

    def to_circumferential(self, backlash_type: str, value: float) -> float:
        """Circumferential backlash for a backlash that is given in another way.

        At the current center distance. All the ways are proportional there.

        Parameters
        ----------
        backlash_type : str
            One of `TYPES`.
        value : float
        """
        return value / self._per_circumferential(backlash_type)

    def check_type(self, backlash_type: str) -> None:
        """Raise if a backlash can't be defined this way."""
        if backlash_type not in self.TYPES:
            raise ValueError(
                f"The backlash of these gears can't be given as '{backlash_type}', "
                f"only as one of {', '.join(self.TYPES)}."
            )
        radii = {"angle1": self.radius1, "angle2": self.radius2}
        if np.isinf(radii.get(backlash_type, 0.0)):
            raise ValueError("A rack doesn't turn, use circumferential instead.")

    def _per_circumferential(self, backlash_type: str) -> float:
        """Value of a backlash type for a circumferential backlash of 1."""
        self.check_type(backlash_type)
        return {
            "circumferential": 1.0,
            "coefficient": 1 / self.module,
            "angle1": 1 / self._operating_radius(self.radius1),
            "angle2": 1 / self._operating_radius(self.radius2),
        }[backlash_type]

    def thinning_for(self, circumferential: float) -> float:
        """Extra thinning for a circumferential backlash at this center distance.

        The total for the two gears, in modules, on top of the thinning they have. Share
        it between the `thinning` parameters of the gears in any proportion. Negative
        makes the teeth thicker.
        """
        missing = circumferential - self.circumferential
        return missing / (2 * self.operating_module)

    def _operating_radius(self, radius: float) -> float:
        return abs(radius) * self.operating_module / self.module


@dataclass
class InvoluteBacklash(Backlash):
    """Backlash of two cylindrical involute gears, or a gear and a rack.

    Involutes stay conjugate at any center distance, so it can adjust the backlash.
    `center_distance` is the only variable. The other properties are calculated from it,
    and setting one of them solves for the center distance. It starts at the reference
    one. No gear is moved by this.

    Attributes
    ----------
    pressure_angle : float
        Transverse pressure angle on the reference pitch circle, radians.
    helix_angle : float
        Helix angle on the reference pitch circle, radians. Only `normal` depends on it.

    See Also
    --------
    Backlash : The other attributes.

    Examples
    --------
    >>> backlash = InvoluteBacklash(
    ...     2.0, 20.0, 40.0, np.pi / 4, np.pi / 4, pressure_angle=np.radians(20)
    ... )
    >>> backlash.along_line_of_action = 0.1
    >>> round(backlash.center_distance, 4)
    60.1449
    >>> round(backlash.angle1, 6)  # line of action / base radius
    0.005321
    """

    pressure_angle: float = field(kw_only=True)
    helix_angle: float = field(default=0.0, kw_only=True)
    _center_distance: float = field(init=False, repr=False)

    TYPES: ClassVar[tuple[str, ...]] = (
        *Backlash.TYPES,
        "along_line_of_action",
        "normal",
    )

    def __post_init__(self):
        super().__post_init__()
        if not 0 < self.pressure_angle < np.pi / 2:
            raise ValueError(
                f"pressure_angle has to be between 0 and 90 deg (in radians): "
                f"{self.pressure_angle}."
            )
        self._center_distance = self.reference_center_distance

    @classmethod
    def from_gears(cls, gear1: Gear, gear2: Gear) -> "InvoluteBacklash":
        """Read the backlash data of two gears, see `reference_half_thickness`.

        The center distance starts at the reference one.
        """
        for gear in (gear1, gear2):
            side = gear.section.primary_side
            if not isinstance(side, InvoluteToothSide | InvoluteUndercutToothSide):
                raise TypeError(
                    f"InvoluteBacklash needs involute teeth, got "
                    f"{type(side).__name__}. Backlash works for every tooth form."
                )
            if gear.section.domain.gamma != 0:
                raise TypeError(
                    "InvoluteBacklash needs cylindrical gears. "
                    "Backlash works for bevels."
                )
        alpha1, alpha2 = (g.section.primary_side.pressure_angle for g in (gear1, gear2))
        if not np.isclose(alpha1, alpha2, rtol=0, atol=1e-6):
            raise ValueError(
                "Gears need the same transverse pressure angle to mesh, got "
                f"{alpha1} and {alpha2}."
            )
        nominal = getattr(gear1, "nominal", None)
        return cls(
            **_pair_data(gear1, gear2),
            pressure_angle=alpha1,
            helix_angle=getattr(nominal, "helix_angle", 0.0),
        )

    @property
    def center_distance(self) -> float:
        """Center distance. For a rack, from the gear center to its pitch line."""
        return self._center_distance

    @center_distance.setter
    def center_distance(self, value: float):
        # written so that nan fails too
        if self.has_rack:
            lowest = 0.0
        else:
            lowest = abs(self._base_radius_sum)
        if not value > 0 or not value >= lowest:
            reason = "the base circles can't overlap"
            if self.has_ring:
                reason = (
                    "in a ring, the base circles can't be closer than "
                    f"{lowest:.6g}. The backlash can only be larger with thinner teeth"
                )
            raise ValueError(
                f"No involute mesh at a center distance of {value}: {reason}."
            )
        self._center_distance = float(value)

    @property
    def working_pressure_angle(self) -> float:
        """Transverse pressure angle at the current center distance."""
        if self.has_rack:
            return self.pressure_angle
        return float(np.arccos(abs(self._base_radius_sum) / self.center_distance))

    @property
    def operating_module(self) -> float:
        """Tooth pitch on the operating pitch circles over pi."""
        ratio = np.cos(self.pressure_angle) / np.cos(self.working_pressure_angle)
        return float(self.module * ratio)

    @property
    def along_line_of_action(self) -> float:
        """Distance between the inactive flanks along the transverse line of action."""
        if self.has_rack:
            offset = self.center_distance - self.reference_center_distance
            value = blm.involute_rack_backlash(
                offset, self.pressure_angle, self._reference_line_of_action
            )
        else:
            value = blm.involute_backlash(
                self._sign * self.center_distance,
                self._base_radius_sum,
                self.pressure_angle,
                self._reference_line_of_action,
            )
        return float(value)

    @along_line_of_action.setter
    def along_line_of_action(self, value: float):
        self.center_distance = self._distance_for(value)

    @property
    def normal(self) -> float:
        """Distance between the inactive flanks, as a feeler gauge measures it.

        Perpendicular to the teeth, so smaller than `along_line_of_action` on helical
        gears.
        """
        return self.along_line_of_action * self._cos_base_helix

    @normal.setter
    def normal(self, value: float):
        self.along_line_of_action = value / self._cos_base_helix

    @property
    def circumferential(self) -> float:
        """Arc gap on the operating pitch circles. For a rack, how far it can travel."""
        return float(self.along_line_of_action / np.cos(self.working_pressure_angle))

    @circumferential.setter
    def circumferential(self, value: float):
        if self.has_rack:
            self.along_line_of_action = value * np.cos(self.pressure_angle)
        else:
            distance = blm.involute_center_distance_from_circumferential(
                value,
                self._base_radius_sum,
                self.pressure_angle,
                self._reference_line_of_action,
            )
            self.center_distance = self._sign * distance

    @property
    def coefficient(self) -> float:
        """Circumferential backlash in modules.

        The same number in the normal section of helical teeth, with the normal module.
        """
        return self.circumferential / self.module

    @coefficient.setter
    def coefficient(self, value: float):
        self.circumferential = value * self.module

    @property
    def angle1(self) -> float:
        """Angle gear 1 can turn while gear 2 is held. 0 for a rack."""
        return self.along_line_of_action / abs(self._base_radius(self.radius1))

    @angle1.setter
    def angle1(self, value: float):
        self._set_angle(value, self.radius1)

    @property
    def angle2(self) -> float:
        """Angle gear 2 can turn while gear 1 is held. 0 for a rack."""
        return self.along_line_of_action / abs(self._base_radius(self.radius2))

    @angle2.setter
    def angle2(self, value: float):
        self._set_angle(value, self.radius2)

    @property
    def radial(self) -> float:
        """How far the gears can move until the backlash is gone.

        External gears towards each other, a pinion away from the center of its ring.
        """
        return self._sign * (self.center_distance - self._distance_for(0.0))

    def _per_circumferential(self, backlash_type: str) -> float:
        cos_alpha = float(np.cos(self.working_pressure_angle))
        if backlash_type == "along_line_of_action":
            return cos_alpha
        if backlash_type == "normal":
            return cos_alpha * self._cos_base_helix
        return super()._per_circumferential(backlash_type)

    def _set_angle(self, value: float, radius: float):
        if np.isinf(radius):
            raise ValueError("A rack doesn't turn, set circumferential instead.")
        self.along_line_of_action = value * abs(self._base_radius(radius))

    def _distance_for(self, line_of_action: float) -> float:
        """Center distance for a backlash along the line of action."""
        if self.has_rack:
            return self.reference_center_distance + blm.involute_rack_offset(
                line_of_action, self.pressure_angle, self._reference_line_of_action
            )
        return self._sign * blm.involute_center_distance(
            line_of_action,
            self._base_radius_sum,
            self.pressure_angle,
            self._reference_line_of_action,
        )

    def _base_radius(self, radius: float) -> float:
        return float(radius * np.cos(self.pressure_angle))

    @property
    def _base_radius_sum(self) -> float:
        """Sum of the base radii, gear pairs only. Negative with a ring."""
        return self._base_radius(self.radius1 + self.radius2)

    @property
    def _sign(self) -> int:
        """Sign of the center distance in the formulas: -1 with a ring."""
        return -1 if self.has_ring else 1

    @property
    def _reference_line_of_action(self) -> float:
        """Backlash along the line of action at the reference center distance."""
        reference = blm.circumferential_backlash(
            self.module, self.half_thickness1, self.half_thickness2
        )
        return float(reference * np.cos(self.pressure_angle))

    @property
    def _cos_base_helix(self) -> float:
        tan_base = np.tan(self.helix_angle) * np.cos(self.pressure_angle)
        return float(np.cos(np.arctan(tan_base)))


def section_half_thickness(gear: Gear) -> float:
    """Half of the tooth thickness in the base section, before the profile shift.

    In modules, on the pitch circle. With asymmetric teeth, the mean of the two sides.
    """
    primary = gear.section.primary_side
    secondary = gear.section.secondary_side or primary
    return float((primary.half_thickness + secondary.half_thickness) / 2)


def reference_half_thickness(gear: Gear) -> float:
    """Half of the tooth thickness of a gear for its backlash, in modules.

    The base section plus the nominal profile shift. Crowning and end chamfers don't
    count: the backlash is the one at the crown. Neither does anything else that was
    added to the width law. A gear without nominal parameters has no profile shift here.
    """
    half_thickness = section_half_thickness(gear)
    nominal = getattr(gear, "nominal", None)
    shift = getattr(nominal, "profile_shift", 0.0)
    if shift:
        # the same length, in modules of the section
        shift_t = shift * nominal.module / gear.scale
        half_thickness += shift_t * np.tan(gear.section.primary_side.pressure_angle)
    return float(half_thickness)


def _pair_data(gear1: Gear, gear2: Gear) -> dict[str, float]:
    """Fields of Backlash from two gears.

    Bevel gears of different sizes have different modules, each at its own reference
    circle. Theirs is the backlash at the reference circle of gear 1.
    """
    conic = gear1.section.domain.gamma != 0
    if not conic and not np.isclose(gear1.scale, gear2.scale, rtol=1e-9, atol=0):
        raise ValueError(
            "Gears need the same transverse module to mesh, got "
            f"{gear1.scale} and {gear2.scale}."
        )
    return {
        "module": float(gear1.scale),
        "radius1": float(gear1.scale * gear1.section.domain.bend.radius),
        "radius2": float(gear1.scale * gear2.section.domain.bend.radius),
        "half_thickness1": reference_half_thickness(gear1),
        "half_thickness2": reference_half_thickness(gear2),
    }
