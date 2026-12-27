"""Backlash of gear pairs, from tooth thickness and center distance.

Everything is in the transverse section, in real lengths. The backlash without a prefix
is general: it holds for every conjugate tooth form. The functions named involute_...
need the straight line of action and the constant pressure angle of involutes.

Negative backlash means that the teeth overlap.
"""

import numpy as np
from scipy.optimize import brentq

from py_gearworks.functions import inverse_involute_function, involute_function


def circumferential_backlash(module, half_thickness_1, half_thickness_2):
    """Arc gap on the pitch circles of two gears whose pitch circles touch.

    Parameters
    ----------
    module : float or np.ndarray
        Transverse module.
    half_thickness_1, half_thickness_2 : float or np.ndarray
        Half of the tooth thickness on the pitch circle, in modules, with profile shift
        and thinning included. pi / 4 is a standard tooth.

    Examples
    --------
    >>> round(circumferential_backlash(2, np.pi / 4 - 0.02, np.pi / 4 - 0.03), 6)
    0.2
    """
    return 2 * module * (np.pi / 2 - half_thickness_1 - half_thickness_2)


def involute_backlash(center_distance, base_radius_sum, alpha, backlash_ref):
    """Backlash of two external gears along the line of action.

    Parameters
    ----------
    center_distance : float or np.ndarray
    base_radius_sum : float
        Sum of the two base radii.
    alpha : float
        Transverse pressure angle on the reference pitch circles.
    backlash_ref : float
        Backlash along the line of action at the reference center distance, where the
        reference pitch circles touch.
    """
    alpha_w = np.arccos(base_radius_sum / center_distance)
    turn = involute_function(alpha_w) - involute_function(alpha)
    return backlash_ref + 2 * base_radius_sum * turn


def involute_center_distance(backlash, base_radius_sum, alpha, backlash_ref):
    """Center distance for a backlash, the inverse of `involute_backlash`.

    nan if the backlash is so negative that the base circles would overlap.
    """
    turn = (backlash - backlash_ref) / (2 * base_radius_sum)
    alpha_w = inverse_involute_function(involute_function(alpha) + turn)
    return base_radius_sum / np.cos(alpha_w)


def involute_center_distance_from_circumferential(
    circumferential: float, base_radius_sum: float, alpha: float, backlash_ref: float
) -> float:
    """Center distance for an arc gap on the operating pitch circles.

    These circles grow with the center distance, so this one is solved numerically.
    nan if the base circles would overlap. The other parameters are the same as in
    `involute_backlash`.
    """
    inv_ref = involute_function(alpha)

    def error(alpha_w):
        turn = involute_function(alpha_w) - inv_ref
        backlash = backlash_ref + 2 * base_radius_sum * turn
        return backlash - circumferential * np.cos(alpha_w)

    if error(0.0) > 0:
        return float("nan")
    # tan(alpha_w) - alpha_w grows without limit, so the upper end is always positive
    alpha_w = brentq(error, 0.0, np.pi / 2 - 1e-9, xtol=1e-15)
    return float(base_radius_sum / np.cos(alpha_w))


def involute_rack_backlash(offset, alpha, backlash_ref):
    """Backlash of a gear and a rack along the line of action.

    Parameters
    ----------
    offset : float or np.ndarray
        Distance between the pitch line of the rack and the pitch circle of the gear.
    alpha : float
        Transverse pressure angle.
    backlash_ref : float
        Backlash along the line of action at offset 0.
    """
    return backlash_ref + 2 * offset * np.sin(alpha)


def involute_rack_offset(backlash, alpha, backlash_ref):
    """Offset of a rack for a backlash, the inverse of `involute_rack_backlash`."""
    return (backlash - backlash_ref) / (2 * np.sin(alpha))
