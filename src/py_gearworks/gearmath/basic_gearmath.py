"""Basic gear math: simple conversions between ways to describe a gear.

Normal and transverse values of helical teeth, cone angles of bevel pairs, and default
limits and domains.

A helical gear is specified in its normal section (perpendicular to the teeth), but
its section on the engine is the transverse one (perpendicular to the axis).
"""

import numpy as np

from py_gearworks.engine.domain import Bend, GearDomain, HLimits, ToothRange


def transverse_module(module_n, beta):
    """Transverse module of helical teeth, from the normal module.

    Parameters
    ----------
    module_n : float or np.ndarray
        Normal module.
    beta : float or np.ndarray
        Helix angle at the pitch circle.
    """
    return module_n / np.cos(beta)


def transverse_pressure_angle(alpha_n, beta):
    """Transverse pressure angle of helical teeth, from the normal pressure angle.

    Examples
    --------
    >>> alpha_t = transverse_pressure_angle(np.radians(20), np.radians(30))
    >>> round(float(np.degrees(alpha_t)), 3)
    22.796
    """
    return np.arctan(np.tan(alpha_n) / np.cos(beta))


def transverse_coefficient(coefficient_n, beta):
    """Coefficient of the transverse module for the same length as a normal one.

    For lengths that are the same in both sections: addendum, dedendum, profile shift.
    Not for arc lengths along the pitch circle (tooth thickness): those get longer in
    the transverse section by the same factor as the module, so their coefficient is
    the same in both.
    """
    return coefficient_n * np.cos(beta)


def cone_angle_from_teeth(
    num_teeth_1: int, num_teeth_2: int, axis_angle: float = np.pi / 2
):
    """Cone angles of two bevel gears, from their tooth numbers and axis angle.

    Parameters
    ----------
    num_teeth_1 : int
        Number of teeth on gear 1.
    num_teeth_2 : int
        Number of teeth on gear 2.
    axis_angle : float, optional
        Angle between the axes of the two gears (in radians), by default np.pi / 2

    Returns
    -------
    np.ndarray
        Array containing the cone angles (in radians) for gear 1 and gear 2.

    Examples
    --------
    >>> np.degrees(cone_angle_from_teeth(20, 40)).round(2)
    array([ 53.13, 126.87])
    """
    cosfi = np.cos(axis_angle)
    a = float(num_teeth_1)
    b = float(num_teeth_2)
    e = np.sqrt((-(b**2) - 2 * a * b * cosfi - a**2 * cosfi) / (cosfi - 1))
    gamma2 = np.arctan(e / a)
    gamma1 = np.pi - axis_angle - gamma2
    return np.array((gamma1 * 2, gamma2 * 2))


def default_h_o(z: int, h_d: float) -> float:
    """Default outside limit h_o of an external gear, below the dedendum h_d.

    At h = -2, or 0.5 below a deeper dedendum. On small gears halfway between the
    dedendum and the axis.
    """
    radius = z / 2
    h_o = min(h_d - 0.5, -2.0)
    if h_d <= -radius:
        # no room above the axis: left to GearDomain, which raises
        return h_o
    return max(h_o, (h_d - radius) / 2)


def default_domain(
    z: int,
    gamma: float = 0.0,
    h_a: float = 1.0,
    h_d: float = -1.2,
    h_o: float | None = None,
) -> GearDomain:
    """Domain of a complete external gear with z teeth and half-cone angle gamma.

    The limits are signed heights at unit module. h_o None: see `default_h_o`.
    """
    return GearDomain(
        range=ToothRange(-0.5, z),
        bend=Bend(2 / z),
        gamma=gamma,
        h_limits=HLimits(
            h_a=h_a, h_d=h_d, h_o=default_h_o(z, h_d) if h_o is None else h_o
        ),
    )
