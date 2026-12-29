"""Profile mods for the engine: tip reduction, fillets, chamfers.

Each mod implements the ProfileMod protocol of profile.py and sits in one slot of
ProfileMods. Corner mods follow the half rule (ENGINE_DESIGN 2.7): each corner may eat
into at most half of each neighbouring curve, as it was before any corner mod ran.
"""

import warnings
from dataclasses import dataclass, replace

import py_gearworks.curves as crv
from py_gearworks.defs import DELTA
from py_gearworks.engine.profile import (
    CORNER_NEIGHBOURS,
    CORNER_SLOTS,
    GearProfile,
    ModContext,
    ProfileMod,
    ProfileMods,
    ProfileSlot,
    tip_crossing_h,
)

_TIP_CORNERS = (ProfileSlot.PRIMARY_TIP, ProfileSlot.SECONDARY_TIP)


@dataclass(frozen=True)
class TipReduction(ProfileMod):
    """Lowers the tip of a pointed or nearly pointed tooth.

    The sides cross at h_cross; the tip ends up at min(h_a, h_cross - tip_reduction).
    A tooth whose sides cross more than tip_reduction above h_a is not changed.

    Attributes
    ----------
    tip_reduction : float
        Height below the crossing of the sides, at unit module. Negative
        values do nothing, with a warning.
    target : ProfileSlot
        Always ProfileSlot.ADDENDUM.
    """

    tip_reduction: float
    target: ProfileSlot = ProfileSlot.ADDENDUM

    def __post_init__(self):
        if self.target is not ProfileSlot.ADDENDUM:
            raise ValueError(f"TipReduction acts on the addendum, got {self.target}.")
        if self.tip_reduction < 0:
            # not an error: it would stop an optimizer that passes through here
            warnings.warn(
                f"A negative tip_reduction has no effect: {self.tip_reduction}.",
                stacklevel=3,
            )

    def apply(self, profile: GearProfile, ctx: ModContext) -> GearProfile:
        """Return the profile, trimmed again at the reduced tip if it applies."""
        if self.tip_reduction <= 0:
            return profile
        domain = ctx.domain
        h_a, h_d = domain.h_limits.h_a, domain.h_limits.h_d
        # a crossing more than tip_reduction above h_a doesn't lower the tip
        h_cross = tip_crossing_h(
            domain, ctx.primary, ctx.secondary, h_d, h_a + self.tip_reduction
        )
        if h_cross is None or h_cross - self.tip_reduction >= h_a:
            return profile
        h_tip = h_cross - self.tip_reduction
        if h_tip <= h_d:
            raise ValueError(
                f"Tip reduction {self.tip_reduction} puts the tip (h={h_tip:.4f}) "
                f"below the dedendum (h_d={h_d}): the tooth sides cross at "
                f"h={h_cross:.4f}."
            )
        return ctx.retrim(h_a=h_tip)


def _check_corner(mod: ProfileMod, profile: GearProfile) -> None:
    """Raise if mod can't act on its corner: not a corner, or a sharp tip / root."""
    if mod.target not in CORNER_SLOTS:
        raise ValueError(f"{type(mod).__name__} acts on a corner, got {mod.target}.")
    land = ProfileSlot.ADDENDUM if mod.target in _TIP_CORNERS else ProfileSlot.DEDENDUM
    if not profile[land].active:
        kind = "tip" if land is ProfileSlot.ADDENDUM else "root"
        raise NotImplementedError(
            f"{type(mod).__name__} on '{mod.target.value}': the tooth has a sharp "
            f"{kind}, mods on sharp corners are not supported yet."
        )


def _check_half_rule(
    mod: ProfileMod,
    profile: GearProfile,
    ctx: ModContext,
    eaten_in: float,
    eaten_out: float,
) -> None:
    """Raise if a corner mod eats into more than half of a neighbouring curve.

    eaten_in, eaten_out: length taken from the curve running into the corner and from
    the one leaving it, measured from the corner.
    """
    pairs = zip(CORNER_NEIGHBOURS[mod.target], (eaten_in, eaten_out), strict=True)
    for slot, eaten in pairs:
        half = ctx.half_length(slot, profile)
        if eaten > half + DELTA:
            raise NotImplementedError(
                f"{type(mod).__name__} on '{mod.target.value}' takes {eaten:.4f} of "
                f"the {slot.value} ({2 * half:.4f} long). Up to half of it is "
                "supported, so that mods on neighbouring corners can't collide."
            )


@dataclass(frozen=True)
class Fillet(ProfileMod):
    """Tangent arc at a corner.

    On a sphere (bevel) the arc is a small circle on the sphere, and radius is its 3D
    radius (not the geodesic one).

    Attributes
    ----------
    radius : float
        At unit module. 0 leaves the corner sharp.
    target : ProfileSlot
        One of the corner slots.
    """

    radius: float
    target: ProfileSlot

    def __post_init__(self):
        if self.target not in CORNER_SLOTS:
            raise ValueError(f"Fillet acts on a corner, got {self.target}.")
        if self.radius < 0:
            raise ValueError(f"Fillet radius can't be negative: {self.radius}.")

    def apply(self, profile: GearProfile, ctx: ModContext) -> GearProfile:
        """Return the profile with the corner rounded."""
        if self.radius == 0:
            return profile
        _check_corner(self, profile)
        curve_in, curve_out = profile.corner_neighbours(self.target, ctx.domain.bend)
        try:
            tarc = crv.calc_tangent_arc(
                curve_in,
                curve_out,
                self.radius,
                corner=(1.0, 0.0),
                bounds1=(0.0, 1.0),
                bounds2=(0.0, 1.0),
            )
        except crv.FilletError as err:
            slot_in, slot_out = CORNER_NEIGHBOURS[self.target]
            raise crv.FilletError(
                f"No fillet of radius {self.radius} fits at '{self.target.value}', "
                f"between the {slot_in.value} and the {slot_out.value}."
            ) from err
        _check_half_rule(
            self,
            profile,
            ctx,
            eaten_in=(1 - tarc.s1) * curve_in.length,
            eaten_out=tarc.s2 * curve_out.length,
        )
        return profile.with_corner(self.target, tarc.s1, tarc.s2, tarc.arc)


@dataclass(frozen=True)
class Chamfer(ProfileMod):
    """Straight cut across a corner: a line on a plane, a great circle on a sphere.

    Attributes
    ----------
    length : float
        Measured along each of the two curves from the corner, at unit module.
        0 leaves the corner sharp.
    target : ProfileSlot
        One of the corner slots.
    """

    length: float
    target: ProfileSlot

    def __post_init__(self):
        if self.target not in CORNER_SLOTS:
            raise ValueError(f"Chamfer acts on a corner, got {self.target}.")
        if self.length < 0:
            raise ValueError(f"Chamfer length can't be negative: {self.length}.")

    def apply(self, profile: GearProfile, ctx: ModContext) -> GearProfile:
        """Return the profile with the corner cut off."""
        if self.length == 0:
            return profile
        _check_corner(self, profile)
        _check_half_rule(self, profile, ctx, self.length, self.length)
        domain = ctx.domain
        curve_in, curve_out = profile.corner_neighbours(self.target, domain.bend)
        s_in = 1 - self.length / curve_in.length
        s_out = self.length / curve_out.length
        p0, p1 = curve_in(s_in), curve_out(s_out)
        if domain.bend.kappa == 0 or domain.gamma == 0:
            cut = crv.LineCurve(p0, p1)
        else:
            cut = crv.ArcCurve.from_2_point_center(
                p0=p0, p1=p1, center=domain.center_sphere
            )
        return profile.with_corner(self.target, s_in, s_out, cut)


def root_fillet_factor(
    profile: GearProfile,
    ctx: ModContext,
    mods: ProfileMods,
    min_land: float = 0.0,
    tol: float = 1e-3,
) -> float:
    """Largest factor up to 1 that makes the root fillets fit.

    A fillet that doesn't fit raises in the engine. This is for the layers above, to
    limit the radius before it gets there.

    Parameters
    ----------
    profile : GearProfile
        Trimmed profile, without mods.
    ctx : ModContext
    mods : ProfileMods
        Mods of the section, with a `Fillet` in the root slots. The tip corners don't
        count: the half rule keeps them independent of the root.
    min_land : float
        Length of the root land that has to be left between the fillets.
    tol : float
        How far the result may be below the largest factor. It is never above.

    Returns
    -------
    float
        1 if the fillets fit as they are, 0 if none does, e.g. on a sharp root.
    """
    lands = replace(mods, **{slot.value: None for slot in CORNER_SLOTS})
    profile = lands.apply(profile, ctx)

    def fits(factor: float) -> bool:
        def scaled(fillet):
            return replace(fillet, radius=fillet.radius * factor)

        roots = ProfileMods(
            primary_root=scaled(mods.primary_root),
            secondary_root=scaled(mods.secondary_root),
        )
        try:
            filleted = roots.apply(profile, ctx)
        except (NotImplementedError, crv.FilletError):
            return False
        return filleted.dedendum.length >= min_land

    if fits(1.0):
        return 1.0
    low, high = 0.0, 1.0
    while high - low > tol:
        middle = (low + high) / 2
        low, high = (middle, high) if fits(middle) else (low, middle)
    return low


if __name__ == "__main__":
    import matplotlib.pyplot as plt
    import numpy as np

    from py_gearworks.engine.domain import Bend, GearDomain, HLimits, ToothRange
    from py_gearworks.engine.flanks import InvoluteToothSide
    from py_gearworks.engine.section import GearSection

    TIP, ROOT = ProfileSlot.PRIMARY_TIP, ProfileSlot.PRIMARY_ROOT
    limits = HLimits(h_a=1.0, h_d=-1.25, h_o=-3.0)
    cases = {
        "z20, no mods": (2 / 20, limits, ProfileMods()),
        "z20, fillets 0.1 / 0.3": (
            2 / 20,
            limits,
            ProfileMods.symmetric(tip=Fillet(0.1, TIP), root=Fillet(0.3, ROOT)),
        ),
        "z20, chamfers 0.1 / 0.2": (
            2 / 20,
            limits,
            ProfileMods.symmetric(tip=Chamfer(0.1, TIP), root=Chamfer(0.2, ROOT)),
        ),
        "z8 pointed, tip reduction 0.1 + fillets": (
            2 / 8,
            HLimits(h_a=1.5, h_d=-1.25, h_o=-3.0),
            ProfileMods.symmetric(
                tip=Fillet(0.05, TIP),
                root=Fillet(0.2, ROOT),
                addendum=TipReduction(0.1),
            ),
        ),
        "inside ring z40, fillets": (
            -2 / 40,
            limits,
            ProfileMods.symmetric(tip=Fillet(0.1, TIP), root=Fillet(0.3, ROOT)),
        ),
        "rack, asymmetric": (
            0.0,
            limits,
            ProfileMods(
                primary_tip=Fillet(0.15, TIP),
                secondary_tip=Chamfer(0.1, ProfileSlot.SECONDARY_TIP),
                primary_root=Fillet(0.35, ROOT),
            ),
        ),
    }
    corner_slots = set(CORNER_SLOTS)
    fig, axes = plt.subplots(2, 3, figsize=(15, 9))
    for ax, (name, (kappa, case_limits, mods)) in zip(
        axes.flat, cases.items(), strict=True
    ):
        domain = GearDomain(ToothRange(-0.5, 3), Bend(kappa), 0.0, case_limits)
        section = GearSection(domain, InvoluteToothSide(), mods=mods)
        loop = section.boundary()[0]
        pts = loop(np.linspace(0, 1, 3000))
        ax.plot(pts[:, 0], pts[:, 1], color="0.7", lw=1)
        profile = section.profile()
        tooth = profile.profile()(np.linspace(0, 1, 500))
        (x0, y0), (x1, y1) = tooth[:, :2].min(axis=0), tooth[:, :2].max(axis=0)
        ax.set_xlim(x0 - 0.5, x1 + 0.5)
        ax.set_ylim(y0 - 0.5, y1 + 0.5)
        for slot in ProfileSlot:
            curve = profile[slot]
            if curve.active:
                p = curve(np.linspace(0, 1, 100))
                color = "tab:red" if slot in corner_slots else "tab:blue"
                ax.plot(p[:, 0], p[:, 1], color=color, lw=2)
        ax.set_title(name)
        ax.set_aspect("equal")
    fig.suptitle("Profile mods: corner curves in red, gear frame")
    plt.show()
