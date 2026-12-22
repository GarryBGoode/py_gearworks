"""Plots of the new geometry engine: tooth profiles, closures, a helical gear."""

import numpy as np

if __name__ == "__main__":
    import matplotlib.pyplot as plt

    import py_gearworks.engine as eng
    from py_gearworks.engine.flanks import InvoluteToothSide
    from py_gearworks.engine.profile_mods import Chamfer, Fillet, TipReduction

    TIP, ROOT = eng.ProfileSlot.PRIMARY_TIP, eng.ProfileSlot.PRIMARY_ROOT
    STANDARD = eng.HLimits(h_a=1.0, h_d=-1.25, h_o=-3.0)
    FILLETS = eng.ProfileMods.symmetric(tip=Fillet(0.1, TIP), root=Fillet(0.3, ROOT))
    CHAMFERS = eng.ProfileMods.symmetric(tip=Chamfer(0.1, TIP), root=Chamfer(0.2, ROOT))
    involute = InvoluteToothSide()

    def section(teeth, bend, limits, mods=None, closure=None, gamma=0.0):
        """Return an involute GearSection."""
        domain = eng.GearDomain(teeth, bend, gamma, limits, closure)
        mods = eng.ProfileMods() if mods is None else mods
        return eng.GearSection(domain, involute, mods=mods)

    def slot_color(slot):
        """Return the plot color of a profile slot."""
        if slot in eng.CORNER_SLOTS:
            return "k"
        return {
            eng.ProfileSlot.PRIMARY: "tab:blue",
            eng.ProfileSlot.ADDENDUM: "tab:red",
            eng.ProfileSlot.SECONDARY: "tab:green",
            eng.ProfileSlot.DEDENDUM: "tab:orange",
        }[slot]

    # One involute tooth, trimmed and modified, unit frame. Neighbours in grey,
    # corner curves in black.
    z20, z8 = eng.Bend(curvature=2 / 20), eng.Bend(curvature=2 / 8)
    one = eng.ToothRange(-0.5, 1)
    pointed = eng.HLimits(h_a=1.6, h_d=-1.25, h_o=-3.0)
    asymmetric = eng.ProfileMods(
        primary_tip=Fillet(0.15, TIP),
        secondary_tip=Chamfer(0.1, eng.ProfileSlot.SECONDARY_TIP),
        secondary_root=Fillet(0.15, eng.ProfileSlot.SECONDARY_ROOT),
        primary_root=Fillet(0.4, ROOT),
    )
    cases = {
        "z20 standard": section(one, z20, STANDARD),
        "z20 fillets 0.1 / 0.3": section(one, z20, STANDARD, FILLETS),
        "z20 chamfers 0.1 / 0.2": section(one, z20, STANDARD, CHAMFERS),
        "z20 asymmetric mods": section(one, z20, STANDARD, asymmetric),
        "z8 pointed tip": section(one, z8, pointed),
        "z8 tip reduction 0.1 + fillets": section(
            one,
            z8,
            pointed,
            eng.ProfileMods.symmetric(
                tip=Fillet(0.05, TIP),
                root=Fillet(0.2, ROOT),
                addendum=TipReduction(0.1),
            ),
        ),
    }
    s = np.linspace(0, 1, 100)
    fig, axes = plt.subplots(2, 3, figsize=(15, 9))
    for ax, (name, sec) in zip(axes.flat, cases.items(), strict=True):
        profile = sec.profile_unit()
        chain = profile.profile()
        for k in (-1, 1):
            pts = sec.domain.bend.motion(k)(chain(np.linspace(0, 1, 600)))
            ax.plot(pts[:, 0], pts[:, 1], color="0.75")
        for slot in eng.ProfileSlot:
            curve = profile[slot]
            if curve.active:
                pts = curve(s)
                ax.plot(pts[:, 0], pts[:, 1], color=slot_color(slot), lw=2)
        heights = sec.heights()
        ax.plot(0, 0, "k+")
        ax.set_title(f"{name}\nh_tip={heights.h_tip:.3f}, h_root={heights.h_root:.3f}")
        ax.set_xlim(-2.0, 2.0)
        ax.set_ylim(-2.2, 2.2)
        ax.set_aspect("equal")
        ax.grid(True)
    fig.suptitle(
        "GearSection.profile_unit(), involute sides, unit frame "
        "(primary blue, addendum red, secondary green, dedendum orange, corners black)"
    )

    # Closure of incomplete gears and racks, the toothed loop starts at the dot.
    ring, rack = eng.Bend(curvature=-2 / 40), eng.Bend(curvature=0)
    high = eng.HLimits(h_a=2.5, h_d=-1.25, h_o=-3.0)
    closures = {
        "root level": section(eng.ToothRange(-0.5, 7), z20, STANDARD),
        "tip level": section(eng.ToothRange(0, 7), z20, STANDARD),
        "tip level, sharp tip": section(eng.ToothRange(0, 7), z20, high),
        "mixed levels": section(eng.ToothRange(-0.5, 7.5), z20, STANDARD),
        "sector 2 + 2, fillets": section(
            eng.ToothRange(-0.5, 7), z20, STANDARD, FILLETS, eng.Closure(2, 2)
        ),
        "rack 1 + 1, chamfers": section(
            eng.ToothRange(-0.5, 5), rack, STANDARD, CHAMFERS, eng.Closure(1, 1)
        ),
        "inside ring, fillets": section(
            eng.ToothRange(-0.5, 7), ring, STANDARD, FILLETS
        ),
        "full inside ring, chamfers 0.1": section(
            eng.ToothRange(-0.5, 40),
            ring,
            STANDARD,
            eng.ProfileMods.symmetric(tip=Chamfer(0.1, TIP), root=Chamfer(0.1, ROOT)),
        ),
    }
    fig, axes = plt.subplots(2, 4, figsize=(16, 8))
    for ax, (name, sec) in zip(axes.flat, closures.items(), strict=True):
        for loop in sec.boundary():
            pts = loop(np.linspace(0, 1, 4000))
            ax.plot(pts[:, 0], pts[:, 1], lw=1)
            ax.plot(*pts[0, :2], "k.")
        ax.set_title(name)
        ax.set_aspect("equal")
    fig.suptitle("GearSection.boundary(), involute sides")

    # Helical spur gear with fillets: the section extruded and twisted, 5 sections.
    n_teeth, module, face_width, twist = 20, 2.0, 15.0, 0.3
    gear = eng.Gear(
        section=section(
            eng.ToothRange(-0.5, n_teeth),
            eng.Bend(curvature=2 / n_teeth),
            STANDARD,
            FILLETS,
        ),
        width_law=eng.OverlayLaw(
            {
                "placement.z": eng.Offset_WF(lambda w: w * face_width / module),
                "placement.yaw": eng.Offset_WF(lambda w: w * twist),
            }
        ),
        scale=module,
    )
    fig = plt.figure(figsize=(8, 8))
    ax = fig.add_subplot(projection="3d")
    for w in np.linspace(0, 1, 5):
        for loop in gear.boundary_at(w):
            pts = loop(np.linspace(0, 1, 4000))
            ax.plot(*pts.T, color="tab:blue", lw=1)
        pts = gear.profile_at(w).profile()(np.linspace(0, 1, 300))
        ax.plot(*pts.T, color="tab:red", lw=2)
    ax.set_aspect("equal")
    ax.set_title(
        f"Helical gear, z={n_teeth}, m={module}, b={face_width}, twist={twist} rad, "
        "fillets 0.1 / 0.3, tooth 0 in red"
    )
    plt.show()
