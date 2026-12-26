from dataclasses import dataclass
from enum import Enum

import numpy as np

from py_gearworks.defs import PI
from py_gearworks.engine.domain import (
    Bend,
    GearDomain,
    HLimits,
    Placement,
    ToothRange,
)
from py_gearworks.engine.flanks import InvoluteToothSide, InvoluteUndercutToothSide
from py_gearworks.engine.flanks.involute import OctoidUndercutToothSide
from py_gearworks.engine.gear import (
    Gain_WF,
    Gear,
    Offset_WF,
    OverlayLaw,
    Override_WF,
    Gain_WF,
    WidthFunc,
)
from py_gearworks.engine.profile import ProfileMods, ProfileSlot
from py_gearworks.engine.profile_mods import Chamfer, Fillet, TipReduction
from py_gearworks.engine.section import GearSection
from py_gearworks.defs import OUT


@dataclass(frozen=True)
class PitchSurface:
    """Pitch surface of a gear between its ends: a pitch cylinder or a pitch cone.

    Places the sections along the width and is the shared context of the other
    paramaps (ENGINE_DESIGN 4.5). All lengths are in the gear frame, at the unit
    module of the base section.

    The sections of a cone stay on spheres around one apex: a section at w is
    scaled about the gear center by ``scale_at_w(w)`` and shifted by ``z_at_w(w)``,
    which keeps the apex fixed. A cylinder has scale 1 everywhere.

    Records design intent: a user overlay stacked on top can change the actual
    sections, which engine code reads from ``Gear.section_at(w)``.

    Attributes
    ----------
    kappa : float
        Signed pitch curvature of the base section, 2 / z for an external gear.
    unit_width : float
        Face width at unit module, b / m, measured along the pitch surface.
    gamma : float
        Half-cone angle, 0 for a cylinder.

    Examples
    --------
    >>> PS = PitchSurface.cone(kappa=2 / 20, gamma=PI / 4, unit_width=4.0)
    >>> round(float(PS.scale_at_w(1.0)), 4)
    0.7172
    >>> round(float(PS.radius_at_w(0.5)), 4)
    8.5858
    """

    kappa: float
    unit_width: float
    gamma: float = 0.0

    def __post_init__(self):
        if self.unit_width <= 0:
            raise ValueError(f"unit_width has to be positive: {self.unit_width}.")
        if self.scale_at_w(1.0) <= 0:
            raise ValueError(
                f"The face width ({self.unit_width} at unit module) reaches past the "
                f"cone apex (cone distance {self.cone_distance:.4g})."
            )

    @classmethod
    def cylinder(cls, kappa: float, unit_width: float) -> "PitchSurface":
        """Pitch cylinder: spur, helical gears, inside rings, racks (kappa = 0)."""
        return cls(kappa=kappa, unit_width=unit_width, gamma=0.0)

    @classmethod
    def cone(cls, kappa: float, gamma: float, unit_width: float) -> "PitchSurface":
        """Pitch cone of half-cone angle gamma: bevel and crown gears."""
        return cls(kappa=kappa, unit_width=unit_width, gamma=gamma)

    @property
    def is_cone(self) -> bool:
        """True if the sections change size along the width."""
        return self.gamma != 0 and self.kappa != 0

    @property
    def apex_height(self) -> float:
        """Height of the cone apex above the base section, inf for a cylinder."""
        if not self.is_cone:
            return float("inf")
        return 1 / (self.kappa * np.tan(self.gamma))

    @property
    def cone_distance(self) -> float:
        """Distance of the base pitch circle from the apex, inf for a cylinder."""
        if not self.is_cone:
            return float("inf")
        return 1 / (self.kappa * np.sin(self.gamma))

    def v_at_w(self, w):
        """Distance of the section at w off the base section's carrier surface."""
        return np.asarray(w) * self.unit_width

    def w_at_v(self, v):
        """Inverse of v_at_w."""
        return np.asarray(v) / self.unit_width

    def scale_at_w(self, w):
        """Scale of the section at w about the gear center."""
        return 1 - self.v_at_w(w) * np.sin(self.gamma) * self.kappa

    def z_at_w(self, w):
        """Axial position of the section at w."""
        return self.v_at_w(w) * np.cos(self.gamma)

    def radius_at_w(self, w):
        """Pitch radius of the section at w, signed like 1 / kappa; inf for a rack."""
        if self.kappa == 0:
            return np.asarray(w) * 0 + np.inf
        return self.scale_at_w(w) / self.kappa

    def vary(self) -> dict[str, WidthFunc]:
        """Width-law entries: placement.z, and scale on a cone."""
        vary = {"placement.z": Offset_WF(self.z_at_w)}
        if self.is_cone:
            vary["scale"] = Gain_WF(self.scale_at_w)
        return vary

    def gen_paramap(self) -> OverlayLaw:
        """Generate the width-law parameter map for this cone."""
        return OverlayLaw(self.vary())


def profile_shift_paramap(
    shift_coefficient, alpha, undercut=True, symmetric=True
) -> OverlayLaw:
    ta = np.tan(alpha)
    vary1 = {"primary_side.half_thickness": Offset_WF(lambda w: shift_coefficient * ta)}
    if not symmetric:
        vary2 = {
            "secondary_side.half_thickness": Offset_WF(lambda w: shift_coefficient * ta)
        }
        vary1 |= vary2
    vary3 = {"domain.h_limits.h_a": Offset_WF(lambda w: shift_coefficient)}
    vary4 = {"domain.h_limits.h_d": Offset_WF(lambda w: shift_coefficient)}

    vary = vary1 | vary3 | vary4
    if undercut:
        vary5 = {"primary_side.cutter_tip_h": Offset_WF(lambda w: shift_coefficient)}
        vary = vary | vary5
    return OverlayLaw(vary)


def helical_paramap(beta, PS: PitchSurface) -> OverlayLaw:
    if PS.kappa == 0:
        vary = {"placement.y": Offset_WF(lambda w: np.tan(beta) * PS.v_at_w(w))}
    else:
        if PS.gamma == 0:
            vary = {
                "placement.yaw": Offset_WF(
                    lambda w: np.tan(beta) * PS.kappa * PS.v_at_w(w)
                )
            }
        else:
            vary = {
                "placement.yaw": Offset_WF(
                    lambda w: (
                        (np.tan(beta) * PS.kappa * PS.v_at_w(w)) / PS.scale_at_w(w)
                    )
                )
            }
    return OverlayLaw(vary)


def default_domain(z, gamma, h_limity=HLimits(1, -1.2, -3)):
    return GearDomain(
        range=ToothRange(-0.5, z),
        bend=Bend(2 / z),
        gamma=gamma,
        h_limits=h_limity,
    )


if __name__ == "__main__":
    from ocp_vscode import show

    from py_gearworks.output.cad import build_part
    from py_gearworks.output.spline import placement_sampling

    z = 35
    alpha = np.radians(20)
    gamma = np.radians(80)
    module = 4
    width = 30
    beta = np.radians(30)
    x = 0.5

    PS = PitchSurface.cone(2 / z, gamma, width / module)
    testgear = Gear(
        section=GearSection(
            domain=default_domain(z, gamma),
            primary_side=OctoidUndercutToothSide(
                pressure_angle=alpha, cutter_tip_h=-1.2
            ),
            mods=ProfileMods.symmetric(
                tip=Fillet(radius=0.1, target=ProfileSlot.PRIMARY_TIP),
                addendum=TipReduction(0.1),
            ),
        ),
        scale=module,
        width_law=PS.gen_paramap()
        + helical_paramap(beta, PS)
        + profile_shift_paramap(x, alpha, undercut=True),
    )

    part = build_part(testgear, placement_sampling(testgear))

    show(part)
