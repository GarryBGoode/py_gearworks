"""GearSection: a 2D gear on its carrier surface, and its closed outline."""

from dataclasses import dataclass, field

import numpy as np

import py_gearworks.curves as crv
from py_gearworks.defs import DELTA
from py_gearworks.engine.domain import GearDomain, Placement
from py_gearworks.engine.profile import (
    GearProfile,
    MirrorToothSideGen,
    ModContext,
    ProfileHeights,
    ProfileMods,
    ToothSideGen,
    profile_heights,
    trim_sides,
)


@dataclass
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
        loops = [self.toothed_loop_unit()]
        if self.domain.bend.kappa < 0 and self.domain.is_complete():
            circle = self.domain.h_circle_unit(self.domain.outside_h())
            loops.append(crv.CurveChain(circle.reversed()))
        return [loop.transformed(self.transform() @ to_center) for loop in loops]

    def toothed_loop_unit(self) -> crv.CurveChain:
        """Teeth of the ToothRange joined by the closure into a loop, unit frame.

        The teeth run in +p direction. The range can start and end at the middle of a
        tooth (integer phase) or of a gap (half-integer phase). The middle is that of
        the addendum / dedendum curve, or the sharp tip / root.

        - Complete circle: the closure joins the last tooth side to the first one. If
          their levels differ, with a step of constant p where `before` and `after`
          meet.
        - Otherwise (sector, rack): lines of constant p down to h_o, and the h_o line
          back to the start.

        Pieces at the same height are built as one curve, so there are no extra seams.
        """
        domain = self.domain
        motion = domain.bend.motion
        closure = domain.resolved_closure()
        complete = domain.is_complete()
        profile = self.profile_unit()

        # n counts half phases: tooth middles are even, gap middles are odd
        limits = np.array([domain.range.start, domain.range.end]) * 2
        n_start, n_end = (int(n) for n in np.round(limits))
        if np.any(np.abs(limits - (n_start, n_end)) > DELTA) or n_end <= n_start:
            raise NotImplementedError(
                "A ToothRange can only start and end at whole or half phases for now, "
                f"got {domain.range}."
            )

        def side(n):
            """Tooth side with its corners, between half phases n and n + 1."""
            k = (n + 1) // 2
            if n % 2:
                # gap middle to tooth k's middle; primary_root belongs to tooth k - 1
                return [
                    profile.primary_root.transformed(motion(k - 1)),
                    profile.primary.transformed(motion(k)),
                    profile.primary_tip.transformed(motion(k)),
                ]
            slots = (profile.secondary_tip, profile.secondary, profile.secondary_root)
            return [curve.transformed(motion(k)) for curve in slots]

        def land(n):
            """Addendum or dedendum around half phase n."""
            curve = profile.dedendum if n % 2 else profile.addendum
            return curve.transformed(motion(n // 2))

        curves = side(n_start)
        for n in range(n_start + 1, n_end):
            curves += [land(n), *side(n)]
        first, last = curves[0](0), curves[-1](1)

        # far ends of the closure
        start = motion(-closure.before)(land(n_start)(0.5))
        end = motion(closure.after)(land(n_end)(0.5))

        if complete and np.linalg.norm(end - start) < DELTA:
            return crv.CurveChain(*curves, domain.h_curve_unit(last, first))

        curves = [
            domain.h_curve_unit(start, first),
            *curves,
            domain.h_curve_unit(last, end),
        ]
        if complete:
            curves.append(domain.p_curve_unit(end, start))
        else:
            h_o = domain.outside_h()
            start_o = domain.move_to_h_unit(start, h_o)
            end_o = domain.move_to_h_unit(end, h_o)
            curves += [
                domain.p_curve_unit(end, end_o),
                domain.h_curve_unit(start_o, end_o).reversed(),
                domain.p_curve_unit(start_o, start),
            ]
        return crv.CurveChain(*curves)
