"""Contact of gear teeth in the transverse section, for the new engine.

Angles are in radians, `gamma` is the half-cone angle. A pitch radius is signed:
negative for a ring.
"""

import numpy as np


def base_circle_height(radius: float, gamma: float, pressure_angle: float) -> float:
    """Height h of the involute base circle over the pitch circle.

    Negative on external gears, positive on rings. On a cone it is measured along the
    sphere, where the base cone has sin(gamma_b) = sin(gamma) cos(alpha).

    Parameters
    ----------
    radius : float
        Pitch radius. Finite: a rack has no base circle.
    gamma : float
        0 for a cylindrical gear.
    pressure_angle : float
        Transverse pressure angle at the pitch circle.

    Examples
    --------
    >>> round(base_circle_height(10.0, 0.0, np.radians(20)), 6)
    -0.603074
    """
    if gamma == 0:
        return float(radius * (np.cos(pressure_angle) - 1))
    gamma_base = np.arcsin(np.sin(gamma) * np.cos(pressure_angle))
    return float(radius / np.sin(gamma) * (gamma_base - gamma))


def base_tangent_angle(gamma: float, pressure_angle: float) -> float:
    """Angle on the sphere from the pitch point to where the base cone is touched.

    Along the great circle that is the line of action of spherical involute bevels. On a
    plane the same distance is radius * sin(alpha).
    """
    return float(np.arctan2(np.sin(gamma) * np.sin(pressure_angle), np.cos(gamma)))


def octoid_contact_limit(gamma: float, pressure_angle: float) -> float:
    """Roll of the generating crown gear where octoid contact has to end.

    Along the path of contact the distance from the gear axis decreases down to this
    roll angle, then it grows again. It is what the base circle is for an involute.

    With u = sin(roll), the distance is smallest where
    u (1 - cos^2(alpha) u^2) = tan(gamma) tan(alpha). On large cone angles there is no
    such place, and the result is pi / 2.

    Returns
    -------
    float
        Positive angle, up to pi / 2. For the path below the pitch circle of a gear with
        this half-cone angle.
    """
    cos2 = np.cos(pressure_angle) ** 2
    if np.isclose(gamma, np.pi / 2):
        return float(np.pi / 2)
    target = np.tan(gamma) * np.tan(pressure_angle)
    # the first of the three roots of the cubic, on the rising part of the left side
    u_max = min(1.0, 1 / np.sqrt(3 * cos2))
    if u_max * (1 - cos2 * u_max**2) <= target:
        return float(np.pi / 2)
    amplitude = 2 / np.sqrt(3 * cos2)
    u = amplitude * np.sin(np.arcsin(3 * target / amplitude) / 3)
    return float(np.arcsin(u))
