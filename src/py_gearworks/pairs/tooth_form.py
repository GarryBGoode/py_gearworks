"""What depends on the tooth form of a pair: mate checks and the kind of backlash.

The form is read from the tooth sides of the base sections, not from the class of the
gear, so gears made directly from engine parts work the same way as presets.
"""

import numpy as np

from py_gearworks.engine.flanks import (
    CycloidToothSide,
    InvoluteToothSide,
    InvoluteUndercutToothSide,
    OctoidToothSide,
    OctoidUndercutToothSide,
)
from py_gearworks.engine.gear import Gear
from py_gearworks.engine.profile import ToothSideGen
from py_gearworks.gearmath.backlash import circumferential_backlash
from py_gearworks.pairs.backlash import (
    Backlash,
    InvoluteBacklash,
    section_half_thickness,
)

INVOLUTE_SIDES = (InvoluteToothSide, InvoluteUndercutToothSide)
OCTOID_SIDES = (OctoidToothSide, OctoidUndercutToothSide)


def cylindrical_backlash(gear1: Gear, gear2: Gear) -> Backlash:
    """Check that the teeth of two cylindrical gears match, and return their backlash.

    It is the backlash that the thinning of the gears gives. The center distance of
    involute gears is set for that, so it follows the profile shifts.

    Raises
    ------
    ValueError
        If the teeth don't fit each other.
    NotImplementedError
        If pairs don't support the tooth form.
    """
    sides1, sides2 = _sides(gear1), _sides(gear2)
    sides = (*sides1, *sides2)
    if all(isinstance(side, INVOLUTE_SIDES) for side in sides):
        _check_centered_teeth(gear1, gear2)
        for gear_sides in (sides1, sides2):
            if not _same(*(side.pressure_angle for side in gear_sides)):
                raise NotImplementedError(
                    "Pairs of asymmetric involute gears are not supported yet."
                )
        backlash = InvoluteBacklash.from_gears(gear1, gear2)
        # without the profile shift, thinning is all that is missing from pi / 4
        from_thinning = circumferential_backlash(
            backlash.module,
            section_half_thickness(gear1),
            section_half_thickness(gear2),
        )
        backlash.line_of_action = from_thinning * np.cos(backlash.pressure_angle)
        return backlash
    if all(isinstance(side, CycloidToothSide) for side in sides):
        _check_centered_teeth(gear1, gear2)
        for side1, side2 in zip(sides1, sides2, strict=True):
            _check_rolling_radii(side1, side2)
        return Backlash.from_gears(gear1, gear2)
    names = [type(gear.section.primary_side).__name__ for gear in (gear1, gear2)]
    raise NotImplementedError(
        f"No cylindrical pairs of {names[0]} and {names[1]}: both gears have to be "
        "involute, or both cycloid."
    )


def bevel_backlash(gear1: Gear, gear2: Gear) -> Backlash:
    """Check that the teeth of two bevel gears match, and return their backlash.

    Octoid, spherical involute or cycloid teeth, the same form on both gears.

    Raises
    ------
    ValueError
        If the teeth don't fit each other.
    NotImplementedError
        If pairs don't support the tooth form.
    """
    sides1, sides2 = _sides(gear1), _sides(gear2)
    sides = (*sides1, *sides2)
    if all(isinstance(side, CycloidToothSide) for side in sides):
        check_sides = _check_rolling_radii
    elif any(
        all(isinstance(side, form) for side in sides)
        for form in (OCTOID_SIDES, INVOLUTE_SIDES)
    ):
        check_sides = _check_pressure_angles
    else:
        names = [type(gear.section.primary_side).__name__ for gear in (gear1, gear2)]
        raise NotImplementedError(
            f"No bevel pairs of {names[0]} and {names[1]}: both gears have to be "
            "octoid, both spherical involute, or both cycloid."
        )
    _check_centered_teeth(gear1, gear2)
    for side1, side2 in zip(sides1, sides2, strict=True):
        check_sides(side1, side2)
    return Backlash.from_gears(gear1, gear2)


def _sides(gear: Gear) -> tuple:
    """Primary and secondary generators, the same one twice for symmetric teeth.

    In an external pair, primary sides touch primary sides.
    """
    section = gear.section
    return section.primary_side, section.secondary_side or section.primary_side


def _check_centered_teeth(*gears: Gear) -> None:
    """Raise if a tooth is thicker on one side: the placement assumes centered teeth."""
    for gear in gears:
        half1, half2 = (side.half_thickness for side in _sides(gear))
        if not _same(half1, half2):
            raise NotImplementedError(
                "Pairs need teeth with the same half thickness on both sides, got "
                f"{half1} and {half2}."
            )


def _check_pressure_angles(side1: ToothSideGen, side2: ToothSideGen) -> None:
    """Raise if two mating sides have different pressure angles."""
    if not _same(side1.pressure_angle, side2.pressure_angle):
        raise ValueError(
            "Gears need the same transverse pressure angle to mesh, got "
            f"{side1.pressure_angle} and {side2.pressure_angle}."
        )


def _check_rolling_radii(side1: CycloidToothSide, side2: CycloidToothSide) -> None:
    """Raise if the addendum circle of a gear isn't the dedendum circle of its mate."""
    if not (
        _same(side1.rolling_radius_a, side2.rolling_radius_d)
        and _same(side1.rolling_radius_d, side2.rolling_radius_a)
    ):
        raise ValueError(
            "The addendum of a cycloid gear needs the same rolling radius as the "
            "dedendum of its mate. Got addendum, dedendum: "
            f"{side1.rolling_radius_a}, {side1.rolling_radius_d} and "
            f"{side2.rolling_radius_a}, {side2.rolling_radius_d}."
        )


def _same(a: float, b: float) -> bool:
    return bool(np.isclose(a, b, rtol=0, atol=1e-6))
