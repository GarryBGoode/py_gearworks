"""Tooth profile mechanism: tooth side generators, profile slots, trim, mods.

The generators are in flanks/, the mods in profile_mods.py (CODING_CONVENTIONS 2.4).
"""

from collections.abc import Callable
from dataclasses import dataclass, replace
from enum import Enum
from typing import Protocol

import numpy as np
from scipy.optimize import brentq, minimize_scalar

import py_gearworks.curves as crv
from py_gearworks.defs import ORIGIN, PI, UP
from py_gearworks.engine.domain import Bend, GearDomain


class ToothSideGen(Protocol):
    """Generator class for tooth side curves.

    GearSection always passes its domain. A generator is free to ignore it, or to
    support only some kinds (e.g. plane only) and raise NotImplementedError for the
    rest. Generators that need the domain derive from DomainToothSideGen.
    """

    def gen_tooth_curve(
        self, domain: GearDomain | None = None
    ) -> crv.Curve | crv.CurveChain:
        """Generate the tooth side curve in unit frame."""
        ...


class DomainToothSideGen(ToothSideGen, Protocol):
    """Tooth side generator that is defined on a GearDomain, and can't do without it.

    Implementations aim to handle every kind of domain: external gear, rack and inside
    ring (sign of kappa), on a plane or a sphere (gamma). A kind not covered yet
    raises NotImplementedError, and the implementation's docstring says which.
    """

    def gen_tooth_curve(
        self, domain: GearDomain | None = None
    ) -> crv.Curve | crv.CurveChain:
        """Generate the tooth side curve in unit frame. The domain is required."""
        if domain is None:
            raise ValueError(f"{type(self).__name__} needs a GearDomain.")
        return self.gen_on_domain(domain)

    def gen_on_domain(self, domain: GearDomain) -> crv.Curve | crv.CurveChain:
        """Generate the tooth side curve on the domain, in unit frame."""
        ...


@dataclass
class MirrorToothSideGen(ToothSideGen):
    """Generator class for mirrored tooth side curves."""

    original: ToothSideGen

    def gen_tooth_curve(
        self, domain: GearDomain | None = None
    ) -> crv.Curve | crv.CurveChain:
        """Generate the mirrored tooth side curve in unit frame.

        By convention, the curve is mirrored about the X axis and the traversal
        direction is reversed.
        """
        return (
            self.original.gen_tooth_curve(domain)
            .mirrored(plane_normal=UP, center=ORIGIN)
            .reversed()
        )


class ProfileSlot(Enum):
    """Named segments of a tooth profile, in chain order. Values are field names.

    The corners carry a side prefix, primary and secondary corners run in opposite
    directions. PRIMARY_ROOT joins the dedendum to the next tooth's primary side.
    """

    PRIMARY = "primary"
    PRIMARY_TIP = "primary_tip"
    ADDENDUM = "addendum"
    SECONDARY_TIP = "secondary_tip"
    SECONDARY = "secondary"
    SECONDARY_ROOT = "secondary_root"
    DEDENDUM = "dedendum"
    PRIMARY_ROOT = "primary_root"


LAND_SLOTS = (ProfileSlot.ADDENDUM, ProfileSlot.DEDENDUM)
SIDE_SLOTS = (ProfileSlot.PRIMARY, ProfileSlot.SECONDARY)
CORNER_SLOTS = (
    ProfileSlot.PRIMARY_TIP,
    ProfileSlot.SECONDARY_TIP,
    ProfileSlot.SECONDARY_ROOT,
    ProfileSlot.PRIMARY_ROOT,
)
CORNER_NEIGHBOURS = {
    ProfileSlot.PRIMARY_TIP: (ProfileSlot.PRIMARY, ProfileSlot.ADDENDUM),
    ProfileSlot.SECONDARY_TIP: (ProfileSlot.ADDENDUM, ProfileSlot.SECONDARY),
    ProfileSlot.SECONDARY_ROOT: (ProfileSlot.SECONDARY, ProfileSlot.DEDENDUM),
    ProfileSlot.PRIMARY_ROOT: (ProfileSlot.DEDENDUM, ProfileSlot.PRIMARY),
}
"""Corner slot: (curve running into the corner, curve leaving it), in chain order.
At PRIMARY_ROOT the leaving curve is the next tooth's primary side."""


def _corner_placeholder(point: np.ndarray) -> crv.Curve:
    """Inactive, zero-length curve marking an unmodified corner."""
    return crv.LineCurve(point, point, active=False)


@dataclass
class GearProfile:
    """The curves of one tooth, one per ProfileSlot, in chain order.

    A sharp tip or root has an inactive addendum or dedendum, an unmodified corner an
    inactive, zero-length corner curve. The dedendum and primary_root run to the next
    tooth.
    """

    primary: crv.Curve | crv.CurveChain
    primary_tip: crv.Curve | crv.CurveChain
    addendum: crv.Curve | crv.CurveChain
    secondary_tip: crv.Curve | crv.CurveChain
    secondary: crv.Curve | crv.CurveChain
    secondary_root: crv.Curve | crv.CurveChain
    dedendum: crv.Curve | crv.CurveChain
    primary_root: crv.Curve | crv.CurveChain

    def __getitem__(self, slot: ProfileSlot) -> crv.Curve | crv.CurveChain:
        return getattr(self, slot.value)

    def curves(self) -> list[crv.Curve | crv.CurveChain]:
        """Return the curves in chain order, inactive ones included."""
        return [self[slot] for slot in ProfileSlot]

    def profile(self) -> crv.CurveChain:
        """Return the full gear tooth profile as a curve chain."""
        return crv.CurveChain(*self.curves())

    def replaced(self, **curves: crv.Curve | crv.CurveChain) -> "GearProfile":
        """Return a copy with some slots replaced, by field name."""
        return replace(self, **curves)

    def transformed(self, transform: crv.PointTransform) -> "GearProfile":
        """Return a transformed copy."""
        return GearProfile(*(curve.transformed(transform) for curve in self.curves()))

    def corner_neighbours(
        self, corner: ProfileSlot, bend: Bend
    ) -> tuple[crv.Curve, crv.Curve]:
        """Return the curves running into and out of a corner, where they meet.

        At PRIMARY_ROOT the primary side is moved to the next tooth (motion(1)), so
        both curves are in the frame of the corner slot.
        """
        slot_in, slot_out = CORNER_NEIGHBOURS[corner]
        curve_out = self[slot_out]
        if corner is ProfileSlot.PRIMARY_ROOT:
            curve_out = curve_out.transformed(bend.motion(1))
        return self[slot_in], curve_out

    def with_corner(
        self, corner: ProfileSlot, s_in: float, s_out: float, curve: crv.Curve
    ) -> "GearProfile":
        """Return a copy with a corner curve, its neighbours cut back to it.

        The curve running into the corner ends at s_in, the one leaving it starts at
        s_out (length-proportional, on the curves as they are now). The corner curve
        is expected to run from one cut to the other.
        """
        slot_in, slot_out = CORNER_NEIGHBOURS[corner]
        return self.replaced(
            **{
                slot_in.value: self[slot_in].trimmed(s1=s_in),
                slot_out.value: self[slot_out].trimmed(s0=s_out),
                corner.value: curve,
            }
        )


def first_crossing_h(
    gap: Callable[[float], float],
    h_start: float,
    h_end: float,
    n_samples: int = 16,
    numpy_like: bool = False,
) -> float | None:
    """First h from h_start towards h_end where gap(h) drops to zero or below.

    gap(h_start) is expected positive. Brackets by sampling, then brentq.
    Returns None if gap stays positive over the whole range.

    numpy_like: gap takes arrays too, the samples are evaluated in one call.
    """
    hs = np.linspace(h_start, h_end, n_samples + 1)
    samples = map(gap, hs)
    if numpy_like:
        try:
            samples = iter(gap(hs))
        except ValueError:
            # a height out of reach. It only matters if it comes before the crossing,
            # so go one by one
            pass
    g_prev = next(samples)
    for h_prev, h, g in zip(hs[:-1], hs[1:], samples, strict=True):
        if g <= 0:
            return float(brentq(gap, h_prev, h)) if g_prev > 0 else float(h_prev)
        g_prev = g
    return None


def _p_at_h(
    domain: GearDomain, side: crv.Curve
) -> Callable[[float | np.ndarray], float | np.ndarray]:
    """Return p of a side (monotone in h) as a numpy-like function of h, unit frame."""

    def p(h):
        return domain.p_of_s(side, domain.s_at_h(side, h))

    return p


def tip_crossing_h(
    domain: GearDomain,
    primary: crv.Curve,
    secondary: crv.Curve,
    h_start: float,
    h_end: float,
) -> float | None:
    """Lowest h in [h_start, h_end] where primary and secondary sides cross.

    The sides are extrapolated by their own curves where they don't reach. None if
    they don't cross in the range.
    """
    p_pri, p_sec = _p_at_h(domain, primary), _p_at_h(domain, secondary)
    return first_crossing_h(
        lambda h: p_sec(h) - p_pri(h), h_start, h_end, numpy_like=True
    )


def trim_sides(
    domain: GearDomain, primary: crv.Curve, secondary: crv.Curve
) -> GearProfile:
    """Trim or extend the two sides into a profile, unit frame.

    Material rule (ENGINE_DESIGN 2.7):

    - the tooth ends at the lowest primary/secondary crossing above h_d, or h_a;
    - the gap ends at the highest crossing of secondary and next primary
      (p + PI) below h_a, or h_d.

    The sides are in the unit frame, oriented by convention: primary from dedendum
    to addendum, secondary from addendum to dedendum. Both monotone in h. The
    inputs are not modified. A sharp tip or root gives an inactive addendum or
    dedendum curve. The corners are unmodified (inactive placeholders).

    Returns
    -------
    GearProfile
    """
    h_a = domain.h_limits.h_a
    h_d = domain.h_limits.h_d
    p_pri, p_sec = _p_at_h(domain, primary), _p_at_h(domain, secondary)

    # material: primary left of secondary, sweep up from the root
    h_tip = tip_crossing_h(domain, primary, secondary, h_d, h_a)
    h_tip = h_a if h_tip is None else h_tip
    # void: secondary left of the next primary, sweep down from the tip
    h_root = first_crossing_h(
        lambda h: p_pri(h) + PI - p_sec(h), h_a, h_d, numpy_like=True
    )
    h_root = h_d if h_root is None else h_root

    primary = primary.trimmed(
        domain.s_at_h(primary, h_root), domain.s_at_h(primary, h_tip)
    )
    secondary = secondary.trimmed(
        domain.s_at_h(secondary, h_tip), domain.s_at_h(secondary, h_root)
    )

    addendum = domain.h_curve_unit(primary(1), secondary(0))
    next_primary_start = domain.bend.motion(1)(primary(0))
    dedendum = domain.h_curve_unit(secondary(1), next_primary_start)
    return GearProfile(
        primary=primary,
        primary_tip=_corner_placeholder(primary(1)),
        addendum=addendum,
        secondary_tip=_corner_placeholder(secondary(0)),
        secondary=secondary,
        secondary_root=_corner_placeholder(secondary(1)),
        dedendum=dedendum,
        primary_root=_corner_placeholder(next_primary_start),
    )


def curve_h_range(
    domain: GearDomain, curve: crv.Curve, n_samples: int = 32
) -> tuple[float, float]:
    """Lowest and highest h along a unit-frame curve, ends included.

    Sampled, then refined with a bounded scalar search around the extreme samples.
    Interior extremes do occur: a chord on a curved domain dips below its ends.
    """
    s = np.linspace(0, 1, n_samples + 1)
    h = domain.xyz_to_hpv_unit(curve(s))[:, 0]

    def extreme(sign: float) -> float:
        i = int(np.argmin(sign * h))
        best = sign * h[i]
        if 0 < i < n_samples:
            res = minimize_scalar(
                lambda x: sign * domain.h_of_s(curve, x),
                bounds=(s[i - 1], s[i + 1]),
                method="bounded",
                options={"xatol": 1e-12},
            )
            best = min(best, float(res.fun))
        return float(sign * best)

    return extreme(1.0), extreme(-1.0)


@dataclass(frozen=True)
class ProfileHeights:
    """Where a profile reaches in h, after the mods, unit frame (ENGINE_DESIGN 2.7).

    Computed from the profile, not stored in it, so it can't go stale when a mod
    replaces curves.

    Attributes
    ----------
    slots : dict[ProfileSlot, tuple[float, float]]
        (low, high) h of each active slot curve.
    labels : dict[tuple[ProfileSlot, str], tuple[float, float]]
        (low, high) h of the labelled members of each side, by side slot and label,
        e.g. the involute range that contact ratio needs.
    """

    slots: dict[ProfileSlot, tuple[float, float]]
    labels: dict[tuple[ProfileSlot, str], tuple[float, float]]

    @property
    def h_tip(self) -> float:
        """Highest point of the profile: h_a, or lower for a sharp or reduced tip."""
        return max(high for _, high in self.slots.values())

    @property
    def h_root(self) -> float:
        """Lowest point of the profile: h_d, or higher for a sharp root."""
        return min(low for low, _ in self.slots.values())

    def h_range(self, slot: ProfileSlot) -> tuple[float, float] | None:
        """Return (low, high) h of a slot's curve, None if it is inactive."""
        return self.slots.get(slot)

    def label_range(self, side: ProfileSlot, label: str) -> tuple[float, float] | None:
        """Return (low, high) h of the members of a side with a label, None if none."""
        return self.labels.get((side, label))


def profile_heights(profile: GearProfile, domain: GearDomain) -> ProfileHeights:
    """Return the h ranges of a unit-frame profile, see ProfileHeights."""
    slots = {
        slot: curve_h_range(domain, profile[slot])
        for slot in ProfileSlot
        if profile[slot].active
    }
    labels = {}
    for side in SIDE_SLOTS:
        curve = profile[side]
        members = curve.curves if isinstance(curve, crv.CurveChain) else [curve]
        for member in members:
            if not (member.active and member.label):
                continue
            low, high = curve_h_range(domain, member)
            key = (side, member.label)
            if key in labels:
                low, high = min(low, labels[key][0]), max(high, labels[key][1])
            labels[key] = (low, high)
    return ProfileHeights(slots=slots, labels=labels)


@dataclass
class ModContext:
    """What a profile mod gets besides the profile.

    Attributes
    ----------
    domain : GearDomain
        The section's domain.
    primary, secondary : Curve or CurveChain
        The sides as the generators made them, untrimmed. Not to be modified; use
        `retrim()` to trim them again.
    reference : GearProfile or None
        The profile after trim and land mods, before any corner mod. Sets the half
        rule (ENGINE_DESIGN 2.7). None: the profile a mod gets is the reference.
    """

    domain: GearDomain
    primary: crv.Curve | crv.CurveChain
    secondary: crv.Curve | crv.CurveChain
    reference: GearProfile | None = None

    def half_length(self, slot: ProfileSlot, profile: GearProfile) -> float:
        """Half the length of a reference curve: how far a corner mod may eat in."""
        reference = profile if self.reference is None else self.reference
        return reference[slot].length / 2

    def retrim(self, h_a: float | None = None) -> GearProfile:
        """Trim the untrimmed sides again, optionally with a different h_a."""
        domain = self.domain
        if h_a is not None:
            domain = replace(domain, h_limits=replace(domain.h_limits, h_a=h_a))
        return trim_sides(domain, self.primary, self.secondary)


class ProfileMod(Protocol):
    """A modification of a trimmed tooth profile: fillet, chamfer, tip reduction...

    Frozen dataclass of float parameters, plus the slot it is attached to. It may act
    on more of the profile than its target slot.
    """

    target: ProfileSlot

    def apply(self, profile: GearProfile, ctx: ModContext) -> GearProfile:
        """Return the modified profile, unit frame."""
        ...


@dataclass(frozen=True)
class ProfileMods:
    """Profile mods of a section, at most one per ProfileSlot.

    The container gives every mod a fixed place, so a WidthLaw can address its
    parameters by path ("mods.primary_root.radius") and a corner can't get two mods.
    Each mod's target has to match its slot.

    Applied in a fixed order: land slots first (tip reduction trims again), then
    corners. Side slots are reserved.
    """

    primary: ProfileMod | None = None
    primary_tip: ProfileMod | None = None
    addendum: ProfileMod | None = None
    secondary_tip: ProfileMod | None = None
    secondary: ProfileMod | None = None
    secondary_root: ProfileMod | None = None
    dedendum: ProfileMod | None = None
    primary_root: ProfileMod | None = None

    def __post_init__(self):
        for slot in ProfileSlot:
            mod = self[slot]
            if mod is None:
                continue
            if slot in SIDE_SLOTS:
                raise NotImplementedError(
                    f"Mods on the tooth sides ('{slot.value}') are not supported yet."
                )
            if mod.target is not slot:
                raise ValueError(
                    f"{type(mod).__name__} targets {mod.target}, but sits in slot "
                    f"'{slot.value}'."
                )

    def __getitem__(self, slot: ProfileSlot) -> ProfileMod | None:
        return getattr(self, slot.value)

    @classmethod
    def symmetric(
        cls,
        tip: ProfileMod | None = None,
        root: ProfileMod | None = None,
        addendum: ProfileMod | None = None,
        dedendum: ProfileMod | None = None,
    ) -> "ProfileMods":
        """Put the same tip and root mods on both sides; their targets are set here."""

        def at(mod, slot):
            return None if mod is None else replace(mod, target=slot)

        return cls(
            primary_tip=at(tip, ProfileSlot.PRIMARY_TIP),
            secondary_tip=at(tip, ProfileSlot.SECONDARY_TIP),
            secondary_root=at(root, ProfileSlot.SECONDARY_ROOT),
            primary_root=at(root, ProfileSlot.PRIMARY_ROOT),
            addendum=addendum,
            dedendum=dedendum,
        )

    def apply(self, profile: GearProfile, ctx: ModContext) -> GearProfile:
        """Apply the mods in their fixed order, return the modified profile.

        The profile after the land mods is the reference of the corner mods' half
        rule.
        """
        for slot in LAND_SLOTS:
            if self[slot] is not None:
                profile = self[slot].apply(profile, ctx)
        ctx = replace(ctx, reference=profile)
        for slot in CORNER_SLOTS:
            if self[slot] is not None:
                profile = self[slot].apply(profile, ctx)
        return profile
