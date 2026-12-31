"""Backlash of gear pairs, from tooth thickness and center distance.

Everything is in the transverse section, in real lengths. The backlash without a prefix
is general: it holds for every conjugate tooth form. The functions named involute_...
need the straight line of action and the constant pressure angle of involutes.

Gears with internal teeth (rings) have negative radii, as everywhere in the engine. The
sum of the base radii and the center distance of a pinion in a ring are negative then.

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


def equivalent_profile_shift(thinning, alpha):
    """Profile shift with the same involute flanks as thinner teeth, in modules.

    Only the flanks are the same, a shift also moves the tips and the roots. Negative
    for thinner teeth.

    Parameters
    ----------
    thinning : float or np.ndarray
        Arc taken off each side of the teeth on the pitch circle, in modules.
    alpha : float or np.ndarray
        Pressure angle in the section of the module, radians.

    Examples
    --------
    >>> round(float(equivalent_profile_shift(0.1, np.radians(20))), 4)
    -0.2747
    """
    return -thinning / np.tan(alpha)


def involute_backlash(center_distance, base_radius_sum, alpha, backlash_ref):
    """Backlash of two gears along the line of action.

    Parameters
    ----------
    center_distance : float or np.ndarray
        Negative with a ring.
    base_radius_sum : float
        Sum of the two base radii, negative with a ring.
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

    nan if there is none: with external gears, if the backlash is so negative that the
    base circles would overlap. With a ring, if the backlash is too large.
    """
    turn = (backlash - backlash_ref) / (2 * base_radius_sum)
    alpha_w = inverse_involute_function(involute_function(alpha) + turn)
    return base_radius_sum / np.cos(alpha_w)


def involute_center_distance_from_circumferential(
    circumferential: float, base_radius_sum: float, alpha: float, backlash_ref: float
) -> float:
    """Center distance for an arc gap on the operating pitch circles.

    These circles grow with the center distance, so this one is solved numerically.
    nan if there is none, as in `involute_center_distance`. The other parameters are
    the same as in `involute_backlash`.
    """
    inv_ref = involute_function(alpha)

    def error(alpha_w):
        turn = involute_function(alpha_w) - inv_ref
        backlash = backlash_ref + 2 * base_radius_sum * turn
        return backlash - circumferential * np.cos(alpha_w)

    # tan(alpha_w) - alpha_w grows without limit, so the upper end always has the sign
    # of the base radius sum
    if error(0.0) * np.sign(base_radius_sum) > 0:
        return float("nan")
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


def internal_tip_clearance(
    tip_radius_1, tip_radius_2, base_radius_1, base_radius_2, center_distance
):
    """Clearance of the tooth tips where a pinion leaves the teeth of its ring.

    With few teeth of difference, the tips of the pinion can run into the tips of the
    ring beside the mesh (trochoid interference). Involute teeth, without backlash.

    Parameters
    ----------
    tip_radius_1, base_radius_1 : float
        Pinion.
    tip_radius_2, base_radius_2 : float
        Ring, positive here.
    center_distance : float
        Positive.

    Returns
    -------
    float
        Angle on the ring between the two tip corners when they pass each other,
        negative if they collide. inf if the pinion doesn't reach the tips of the ring,
        -inf if it reaches beyond them all around.
    """
    r1, r2, a = tip_radius_1, tip_radius_2, center_distance
    if r1 + a <= r2:
        return float("inf")
    if r1 - a >= r2:
        return float("-inf")
    # angles from the line of centers to the crossing of the tip circles
    cos_1 = (r2**2 - r1**2 - a**2) / (2 * a * r1)
    cos_2 = (a**2 + r2**2 - r1**2) / (2 * a * r2)

    def inv_at(radius, base_radius):
        # no involute below the base circle, it starts there
        return involute_function(np.arccos(min(base_radius / radius, 1.0)))

    inv_w = involute_function(np.arccos((base_radius_2 - base_radius_1) / a))
    turn_1 = np.arccos(cos_1) + inv_at(r1, base_radius_1) - inv_w
    turn_2 = np.arccos(cos_2) + inv_at(r2, base_radius_2) - inv_w
    return float(turn_1 * base_radius_1 / base_radius_2 - turn_2)
