"""GearSection: a 2D gear on its carrier surface, and its closed outline."""

from dataclasses import dataclass, field

import numpy as np

import py_gearworks.curves as crv
from py_gearworks.defs import DELTA
from py_gearworks.engine.domain import Bend, GearDomain, Placement
from py_gearworks.engine.profile import (
    GearProfile,
    MirrorToothSideGen,
    ModContext,
    ProfileHeights,
    ProfileMods,
    ProfileSlot,
    ToothSideGen,
    profile_heights,
    trim_sides,
)


@dataclass(frozen=True)
class GearSection:
    """A 2D gear on its carrier surface.

    secondary_side=None means symmetric teeth. It is resolved on
    use (`resolved_secondary_side()`), not on construction, so a WidthLaw that varies
    `primary_side` varies both sides.

    scale and placement position the section in the gear frame: scaled about the gear
    center, then placed. mods are applied to the trimmed profile.
    """

    domain: GearDomain
    primary_side: ToothSideGen
    placement: Placement = field(default_factory=Placement)
    secondary_side: ToothSideGen | None = None
    scale: float = 1.0
    mods: ProfileMods = field(default_factory=ProfileMods)

    def resolved_secondary_side(self) -> ToothSideGen:
        """Return the secondary side generator, the mirrored primary by default."""
        if self.secondary_side is None:
            return MirrorToothSideGen(self.primary_side)
        return self.secondary_side

    def transform(self) -> crv.AffineTransform:
        """Return the transform from center frame to gear frame."""
        return self.placement.to_affine_transform() @ crv.AffineTransform.scaling(
            self.scale
        )

    def profile(self) -> GearProfile:
        """Profile of the reference tooth, mods applied, in the gear frame."""
        to_center = self.domain.bend.transform_to_center().to_affine_transform()
        return self.profile_unit().transformed(self.transform() @ to_center)

    def mod_context(self) -> ModContext:
        """Return the domain and the untrimmed sides, as the mods get them."""
        domain = self.domain
        return ModContext(
            domain=domain,
            primary=self.primary_side.gen_tooth_curve(domain),
            secondary=self.resolved_secondary_side().gen_tooth_curve(domain),
        )

    def trim(self) -> GearProfile:
        """Generate both tooth sides and trim them into a profile, unit frame.

        No mods applied, see `trim_sides()` for the material rule.
        """
        ctx = self.mod_context()
        return trim_sides(ctx.domain, ctx.primary, ctx.secondary)

    def heights(self) -> ProfileHeights:
        """Where the profile reaches in h, after the mods: tip, root, per slot."""
        return profile_heights(self.profile_unit(), self.domain)

    def profile_unit(self) -> GearProfile:
        """Trimmed profile of the reference tooth with the mods applied, unit frame."""
        ctx = self.mod_context()
        profile = trim_sides(ctx.domain, ctx.primary, ctx.secondary)
        return self.mods.apply(profile, ctx)

    def boundary(self) -> list[crv.CurveChain]:
        """Return the closed outline of the section, in the gear frame.

        The first loop has the teeth. A complete inside ring has a second one, the
        outside circle at h_o. Material is on the left of every loop, seen from +z.
        """
        to_center = self.domain.bend.transform_to_center().to_affine_transform()
        loops = [self.toothed_loop_unit(), *self.rim_loops_unit()]
        return [loop.transformed(self.transform() @ to_center) for loop in loops]

    def rim_loops_unit(self) -> list[crv.CurveChain]:
        """Loops of the outline without teeth, unit frame.

        A complete inside ring has one: the outside circle at h_o, running in -p
        direction (material on its left). Everything else has none.
        """
        if self.domain.bend.kappa < 0 and self.domain.is_complete():
            circle = self.domain.h_circle_unit(self.domain.h_limits.h_o)
            return [crv.CurveChain(circle.reversed())]
        return []

    def toothed_loop_unit(self) -> crv.CurveChain:
        """Teeth of the ToothRange joined by the closure into a loop, unit frame.

        See `toothed_loop_parts_unit()` for the pieces.
        """
        bend = self.domain.bend
        return crv.CurveChain(
            *[part.placed(bend) for part in self.toothed_loop_parts_unit()]
        )

    def toothed_loop_parts_unit(self) -> list["LoopPart"]:
        """Pieces of the toothed loop, in loop order, unit frame.

        The teeth run in +p direction. The range can start and end at the middle of a
        tooth (integer phase) or of a gap (half-integer phase). The middle is that of
        the addendum / dedendum curve, or the sharp tip / root.

        - Complete circle: the closure joins the last tooth side to the first one. If
          their levels differ, with a step of constant p where `before` and `after`
          meet.
        - Otherwise (sector, rack): lines of constant p down to h_o, and the h_o line
          back to the start.

        Tooth pieces are profile slots of the reference tooth with the tooth phase
        that moves them into place, so a consumer can process each slot once. The
        closure pieces are free curves. Pieces at the same height are built as one
        curve, so there are no extra seams.
        """
        domain = self.domain
        bend = domain.bend
        closure = domain.resolved_closure()
        complete = domain.is_complete()
        profile = self.profile_unit()

        # n counts half phases: tooth middles are even, gap middles are odd
        n_start, n_end = domain.range.half_phases()

        def slot_part(slot: ProfileSlot, k: int) -> LoopPart:
            return LoopPart(profile[slot], slot, float(k))

        def side(n):
            """Tooth side with its corners, between half phases n and n + 1."""
            k = (n + 1) // 2
            if n % 2:
                # gap middle to tooth k's middle; primary_root belongs to tooth k - 1
                return [
                    slot_part(ProfileSlot.PRIMARY_ROOT, k - 1),
                    slot_part(ProfileSlot.PRIMARY, k),
                    slot_part(ProfileSlot.PRIMARY_TIP, k),
                ]
            slots = (
                ProfileSlot.SECONDARY_TIP,
                ProfileSlot.SECONDARY,
                ProfileSlot.SECONDARY_ROOT,
            )
            return [slot_part(slot, k) for slot in slots]

        def land(n):
            """Addendum or dedendum around half phase n."""
            slot = ProfileSlot.DEDENDUM if n % 2 else ProfileSlot.ADDENDUM
            return slot_part(slot, n // 2)

        parts = side(n_start)
        for n in range(n_start + 1, n_end):
            parts += [land(n), *side(n)]
        first, last = parts[0].placed(bend)(0), parts[-1].placed(bend)(1)

        # far ends of the closure
        start = bend.motion(-closure.before)(land(n_start).placed(bend)(0.5))
        end = bend.motion(closure.after)(land(n_end).placed(bend)(0.5))

        if complete and np.linalg.norm(end - start) < DELTA:
            return [*parts, LoopPart(domain.h_curve_unit(last, first))]

        curves_before = [domain.h_curve_unit(start, first)]
        curves_after = [domain.h_curve_unit(last, end)]
        if complete:
            curves_after.append(domain.p_curve_unit(end, start))
        else:
            h_o = domain.h_limits.h_o
            start_o = domain.move_to_h_unit(start, h_o)
            end_o = domain.move_to_h_unit(end, h_o)
            curves_after += [
                domain.p_curve_unit(end, end_o),
                domain.h_curve_unit(start_o, end_o).reversed(),
                domain.p_curve_unit(start_o, start),
            ]
        return [
            *[LoopPart(curve) for curve in curves_before],
            *parts,
            *[LoopPart(curve) for curve in curves_after],
        ]


@dataclass(frozen=True)
class LoopPart:
    """One piece of a section outline, unit frame.

    Attributes
    ----------
    curve : crv.Curve
        A slot of the reference tooth profile (slot set), or a free curve already in
        place (slot None).
    slot : ProfileSlot or None
    phase : float
        Tooth motion that moves a slot curve into place, see `Bend.motion()`.
    """

    curve: crv.Curve
    slot: ProfileSlot | None = None
    phase: float = 0.0

    def placed(self, bend: Bend) -> crv.Curve:
        """Return the curve moved into place in the loop."""
        if self.slot is None:
            return self.curve
        return self.curve.transformed(bend.motion(self.phase))
