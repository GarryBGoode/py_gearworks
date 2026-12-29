"""Basic gear math: simple conversions between ways to describe a gear.

Normal and transverse values of helical teeth, and cone angles of bevel pairs.

A helical gear is specified in its normal section (perpendicular to the teeth), but
its section on the engine is the transverse one (perpendicular to the axis).
"""

import numpy as np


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


def pointed_rack_height(half_thickness, alpha):
    """Height above the pitch line where the two flanks of a rack tooth meet.

    Parameters
    ----------
    half_thickness : float or np.ndarray
        Half of the tooth thickness on the pitch line. The result has the same unit.
    alpha : float or np.ndarray
        Pressure angle.

    Examples
    --------
    >>> round(float(pointed_rack_height(np.pi / 4, np.radians(20))), 3)
    2.158
    """
    return half_thickness / np.tan(alpha)


def cone_angle_from_teeth(
    num_teeth_1: int, num_teeth_2: int, axis_angle: float = np.pi / 2
):
    """Cone angles of two bevel gears, from their tooth numbers and axis angle.

    The pitch cones roll on each other around a common apex: the half-cone angles add up
    to the axis angle, and their sines have the ratio of the tooth numbers.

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
        Array containing the full cone angles (in radians) for gear 1 and gear 2.

    Examples
    --------
    >>> np.degrees(cone_angle_from_teeth(20, 40)).round(2)
    array([ 53.13, 126.87])
    >>> np.degrees(cone_angle_from_teeth(20, 20, np.radians(60))).round(2)
    array([60., 60.])
    """
    ratio = num_teeth_2 / num_teeth_1
    gamma1 = np.arctan2(np.sin(axis_angle), ratio + np.cos(axis_angle))
    gamma2 = axis_angle - gamma1
    return np.array((gamma1 * 2, gamma2 * 2))
