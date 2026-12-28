"""Paramaps: translate user-level gear parameters into width-law entries.

Each paramap returns a small OverlayLaw, composed with `+` (ENGINE_DESIGN 4.5).
"""

from collections.abc import Callable, Iterable
from dataclasses import dataclass

import numpy as np

import py_gearworks.functions as fn
from py_gearworks.engine.gear import Gain_WF, Offset_WF, OverlayLaw, WidthFunc


@dataclass(frozen=True)
class PitchSurface:
    """Pitch surface of a gear between its ends: a pitch cylinder or a pitch cone.

    Places the sections along the width and is the shared context of the other
    paramaps (ENGINE_DESIGN 4.5). All lengths are in the gear frame, at the unit
    module of the base section.

    The sections of a cone stay on spheres around one apex: a section at w is
    scaled about the gear center by ``scale_at_w(w)`` and shifted by ``z_at_w(w)``,
    which keeps the apex fixed. A cylinder has scale 1 everywhere.

    The section at ``w = anchor`` is the reference section of the gear: it is the base
    section, in the XY plane of the gear frame, at scale 1. Tooth traces start from
    yaw 0 there.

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
    anchor : float
        Width parameter w of the reference section: 0 is the bottom end, 1 the top.
        Nominally between them, but it can be outside of the gear.
        On a cone, the unit module and kappa belong to this section.

    Examples
    --------
    >>> PS = PitchSurface.cone(kappa=2 / 20, gamma=np.pi / 4, unit_width=4.0)
    >>> round(float(PS.scale_at_w(1.0)), 4)
    0.7172
    >>> round(float(PS.radius_at_w(0.5)), 4)
    8.5858
    """

    kappa: float
    unit_width: float
    gamma: float = 0.0
    anchor: float = 0.0

    def __post_init__(self):
        if self.unit_width <= 0:
            raise ValueError(f"unit_width has to be positive: {self.unit_width}.")
        if min(self.scale_at_w(0.0), self.scale_at_w(1.0)) <= 0:
            raise ValueError(
                f"The face width ({self.unit_width} at unit module, anchor "
                f"{self.anchor}) reaches past the cone apex (cone distance "
                f"{self.cone_distance:.4g})."
            )

    @classmethod
    def cylinder(
        cls, kappa: float, unit_width: float, anchor: float = 0.0
    ) -> "PitchSurface":
        """Pitch cylinder: spur, helical gears, inside rings, racks (kappa = 0)."""
        return cls(kappa=kappa, unit_width=unit_width, gamma=0.0, anchor=anchor)

    @classmethod
    def cone(
        cls, kappa: float, gamma: float, unit_width: float, anchor: float = 0.0
    ) -> "PitchSurface":
        """Pitch cone of half-cone angle gamma: bevel and crown gears."""
        return cls(kappa=kappa, unit_width=unit_width, gamma=gamma, anchor=anchor)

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
        """Signed distance of the section at w from the anchor section."""
        return (np.asarray(w) - self.anchor) * self.unit_width

    def w_at_v(self, v):
        """Inverse of v_at_w."""
        return np.asarray(v) / self.unit_width + self.anchor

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


def _side_paths(symmetric: bool) -> tuple[str, ...]:
    """Tooth sides a law has to write.

    The secondary side only if it is a generator of its own (symmetric=False),
    otherwise it mirrors the primary.
    """
    return ("primary_side",) if symmetric else ("primary_side", "secondary_side")


def _tooth_offset_law(
    h_offset: Callable[[float], float],
    thickness_offset: Callable[[float], float],
    undercut: bool,
    symmetric: bool,
    stations: Iterable[float] = (0.0, 1.0),
) -> OverlayLaw:
    """Shift the tooth heights and the half thickness together, in section units.

    The cutter tip of undercut sides follows the heights.
    """
    vary = {
        "domain.h_limits.h_a": Offset_WF(h_offset),
        "domain.h_limits.h_d": Offset_WF(h_offset),
    }
    for side in _side_paths(symmetric):
        vary[f"{side}.half_thickness"] = Offset_WF(thickness_offset)
        if undercut:
            vary[f"{side}.cutter_tip_h"] = Offset_WF(h_offset)
    return OverlayLaw(vary, stations=stations)


def profile_shift_paramap(
    shift_coefficient: float,
    alpha: float,
    undercut: bool = True,
    symmetric: bool = True,
) -> OverlayLaw:
    """Profile shift, constant along the width.

    Parameters
    ----------
    shift_coefficient : float
        Profile shift coefficient x.
    alpha : float
        Pressure angle.
    undercut : bool
        True if the tooth sides are undercut generators, with a `cutter_tip_h`.
    symmetric : bool
        False if the section has a secondary side generator of its own.
    """
    thickness_offset = shift_coefficient * np.tan(alpha)
    return _tooth_offset_law(
        lambda w: shift_coefficient,
        lambda w: thickness_offset,
        undercut=undercut,
        symmetric=symmetric,
    )


def constant_height_paramap(
    PS: PitchSurface, undercut: bool = True, symmetric: bool = True
) -> OverlayLaw:
    """Tooth height constant along the width of a conic gear. No effect on a cylinder.

    By default the teeth of a cone shrink towards the apex with the sections. This
    keeps the depths h_a and h_d at their size at the anchor, as lengths in the gear
    frame.
    The tooth thickness still tapers, so the teeth get slender towards the apex and
    can become pointed, which the output doesn't support along the width.

    It multiplies the depths it receives, so the order matters: put it before
    `profile_shift_paramap` in the sum, then the shift keeps matching the tapered
    thickness. The rim limit h_o, fillets and chamfers still taper.

    The sections are exact, but the surface fit of this law isn't reliable yet: solids
    can be valid and still deviate visibly (TODO.md). On straight teeth, 2 control rows
    over about 8 even stations work.

    Parameters
    ----------
    PS : PitchSurface
    undercut : bool
        True if the tooth sides are undercut generators, with a `cutter_tip_h`.
    symmetric : bool
        False if the section has a secondary side generator of its own.
    """
    if not PS.is_cone:
        return OverlayLaw({})
    paths = ["domain.h_limits.h_a", "domain.h_limits.h_d"]
    if undercut:
        paths += [f"{side}.cutter_tip_h" for side in _side_paths(symmetric)]
    gain = Gain_WF(lambda w: 1 / PS.scale_at_w(w))
    return OverlayLaw(dict.fromkeys(paths, gain))


def crowning_paramap(
    crowning: float, alpha: float, PS: PitchSurface, symmetric: bool = True
) -> OverlayLaw:
    """Lead crowning: the flanks recede towards both ends, along a parabola.

    The middle of the face width (w = 0.5) keeps its thickness, so that is the section
    to position a mating gear with, not w = 0.

    `output.spline.placement_sampling` doesn't see the crowning: on straight teeth it
    gives 2 control rows, which lose it completely (both ends are equally thin). Use a
    `WidthSampling` with at least 3 rows.

    Parameters
    ----------
    crowning : float
        How much each flank recedes at the ends, along its normal in the section. A
        length in the gear frame, at the unit module of the base section.
    alpha : float
        Pressure angle of the section, the transverse one for helical teeth.
    PS : PitchSurface
    symmetric : bool
        False if the section has a secondary side generator of its own.
    """

    def thickness_offset(w):
        depth = crowning * (2 * w - 1) ** 2
        return -depth / np.cos(alpha) / PS.scale_at_w(w)

    offset = Offset_WF(thickness_offset)
    return OverlayLaw(
        {f"{side}.half_thickness": offset for side in _side_paths(symmetric)}
    )


def end_chamfer_paramap(
    chamfer_size: float,
    alpha: float,
    PS: PitchSurface,
    undercut: bool = True,
    symmetric: bool = True,
    bottom: bool = True,
    top: bool = True,
) -> OverlayLaw:
    """Chamfer around the teeth at the end faces, to ease assembly. Cylinders only.

    Towards a chamfered end the tip, the flanks and the root all recede into the
    material, by up to `chamfer_size` at the end face.

    The chamfer is as wide on the end face as it is deep along the axis: 45 degrees on
    straight teeth. It adds to the helix of helical teeth, so the width stays the same
    on both flanks, but the chamfer is steeper on one flank than on the other.

    Conic gears raise NotImplementedError: the surface fit of their chamfer segments
    is not reliable yet.

    Parameters
    ----------
    chamfer_size : float
        Leg length of the chamfer, at the unit module of the base section. 0 is no
        chamfer.
    alpha : float
        Pressure angle of the section, the transverse one for helical teeth.
    PS : PitchSurface
    undercut : bool
        True if the tooth sides are undercut generators, with a `cutter_tip_h`.
    symmetric : bool
        False if the section has a secondary side generator of its own.
    bottom, top : bool
        Which ends to chamfer: bottom is w = 0, top is w = 1.
    """
    if chamfer_size < 0:
        raise ValueError(f"chamfer_size can't be negative: {chamfer_size}.")
    if chamfer_size == 0 or not (bottom or top):
        return OverlayLaw({})
    if PS.is_cone:
        raise NotImplementedError("End chamfers of conic gears aren't supported yet.")
    if (bottom + top) * chamfer_size >= PS.unit_width:
        raise ValueError(
            f"End chamfers of size {chamfer_size} don't fit in the face width "
            f"({PS.unit_width} at unit module)."
        )

    def depth(w):
        """Chamfer depth at w."""
        # distances from the end faces, independent of the anchor
        depth_bottom = chamfer_size - w * PS.unit_width if bottom else 0.0
        depth_top = chamfer_size - (1 - w) * PS.unit_width if top else 0.0
        # past the end faces it stays what it is there
        return np.clip(np.maximum(depth_bottom, depth_top), 0.0, chamfer_size)

    w_chamfer = chamfer_size / PS.unit_width
    stations = [0.0, 1.0]
    if bottom:
        stations.append(w_chamfer)
    if top:
        stations.append(1 - w_chamfer)
    return _tooth_offset_law(
        lambda w: -depth(w),
        # the flank moves by depth along its normal
        lambda w: -depth(w) / np.cos(alpha),
        undercut=undercut,
        symmetric=symmetric,
        stations=stations,
    )


def helical_paramap(
    beta: float, PS: PitchSurface, herringbone: bool = False
) -> OverlayLaw:
    """Helical teeth, as a yaw along the width (a shift in y for a rack).

    The yaw (or shift) is 0 at the anchor of the pitch surface.

    Parameters
    ----------
    beta : float
        Helix angle.
    PS : PitchSurface
    herringbone : bool
        True: the helix turns back at the middle of the width.
    """

    def trace(w):
        """Arc length p of the tooth trace on the pitch surface."""
        v = PS.v_at_w(w)
        if herringbone:
            # folded at the middle, and still 0 at the anchor
            w_fold = np.minimum(w, 1 - w) - min(PS.anchor, 1 - PS.anchor)
            v = w_fold * PS.unit_width
        return np.tan(beta) * v

    if PS.kappa == 0:
        vary = {"placement.y": Offset_WF(trace)}
    else:
        vary = {"placement.yaw": Offset_WF(lambda w: trace(w) / PS.radius_at_w(w))}
    return OverlayLaw(vary, stations=(0, 0.5, 1) if herringbone else (0, 1))


def spiral_bevel_paramap(
    beta: float, PS: PitchSurface, curvature: float = 0.0
) -> OverlayLaw:
    """Spiral or skew bevel teeth with a circular or straight trace.

    The trace is a circular arc or a line in the plane of the crown gear, where the
    pitch cone is unrolled. A mating gear needs both beta and curvature negated.
    The yaw is 0 at the anchor of the pitch surface.

    `helical_paramap` on a cone is a different curve, neither straight nor circular,
    with beta at the anchor.

    Parameters
    ----------
    beta : float
        Spiral angle at the middle of the face width (mean spiral angle). 0 with a
        curvature is a zerol bevel.
    PS : PitchSurface
        Has to be a cone.
    curvature : float
        1 / radius of the trace (the cutter radius of a face-milled gear), at the unit
        module of the base section. 0 is a straight line: a skew bevel. Spiral bevels
        normally have it with the sign of beta.
    """
    if not PS.is_cone:
        raise ValueError("A spiral bevel needs a pitch cone, see helical_paramap.")

    def trace_angle(w):
        """Polar angle of the trace in the crown gear plane, 0 at the middle."""
        R, R_mean = (PS.cone_distance * PS.scale_at_w(x) for x in (w, 0.5))
        return fn.circular_trace_angle(R, R_mean, beta, curvature)

    if not np.all(np.isfinite(trace_angle(np.linspace(0, 1, 101)))):
        raise ValueError(
            f"The tooth trace (spiral angle {beta:.4g} rad, curvature {curvature:.4g}) "
            "doesn't reach across the face width. Reduce either of them."
        )
    start = trace_angle(PS.anchor)
    yaw = Offset_WF(lambda w: (trace_angle(w) - start) / np.sin(PS.gamma))
    return OverlayLaw({"placement.yaw": yaw})


if __name__ == "__main__":
    from ocp_vscode import show

    from py_gearworks.engine.domain import GearDomain
    from py_gearworks.engine.flanks.involute import OctoidUndercutToothSide
    from py_gearworks.engine.gear import Gear
    from py_gearworks.engine.profile import ProfileMods, ProfileSlot
    from py_gearworks.engine.profile_mods import Fillet, TipReduction
    from py_gearworks.engine.section import GearSection
    from py_gearworks.output.cad import build_part
    from py_gearworks.output.spline import placement_sampling

    z = 35
    alpha = np.radians(20)
    gamma = np.radians(75)
    module = 4
    width = 20
    beta = np.radians(30)
    x = 0.5

    PS = PitchSurface.cone(2 / z, gamma, width / module)
    testgear = Gear(
        section=GearSection(
            domain=GearDomain.create_external(z, gamma),
            primary_side=OctoidUndercutToothSide(
                pressure_angle=alpha, cutter_tip_h=-1.2
            ),
            # mods=ProfileMods.symmetric(
            #     tip=Fillet(radius=0.1, target=ProfileSlot.PRIMARY_TIP),
            #     addendum=TipReduction(0.1),
            # ),
        ),
        scale=module,
        width_law=PS.gen_paramap()
        + spiral_bevel_paramap(beta, PS, 0.1)
        + constant_height_paramap(PS),
        # + profile_shift_paramap(x, alpha, undercut=True)
        # + end_chamfer_paramap(0.2, alpha, PS),
    )

    part = build_part(
        testgear, placement_sampling(testgear, testgear.width_law.stations)
    )

    show(part)
