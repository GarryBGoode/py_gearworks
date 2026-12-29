"""Store what the released gears look like: reference data from the `main` branch.

Runs the package of REFERENCE_TAG, the last version before the rework, and writes
tests/reference/main.json. The flanks, presets and meshes of the current code are
compared with it in tests/test_23_main_reference.py.

Run it only to add cases. The old package has to be run in its own process, since both
are called py_gearworks:

    python scripts/make_main_reference.py

What is stored per gear, in world coordinates:

- "profiles": points of one exact tooth at the bottom, middle and top, before any
  fitting. The accurate part of the reference.
- "solid": volume, bounding box and number of faces. The spline fit of `main` is off by
  up to 1.4e-3 modules, so these only allow a rough comparison.
- "radii", "locations": pitch, addendum and dedendum radius, center and face
  locations.

Racks have their corner points instead of profiles: `main` builds them without splines, so
their solids are exact. "flanks" are single tooth side curves at module 1.
"""

import argparse
import io
import json
import logging
import subprocess
import sys
import tarfile
import tempfile
import warnings
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
OUTPUT = REPO_ROOT / "tests" / "reference" / "main.json"
REFERENCE_TAG = "v0.0.26"

N_LEVELS = 3
N_POINTS = 101
DECIMALS = 10

PI = np.pi
SHARP_HEIGHT = (PI / 4) / np.tan(np.radians(20)) * 1.1
DIRECTION = np.array([np.cos(0.7), np.sin(0.7), 0.0])

# class name, arguments. In the terms of `main`: `height` is the width, `cone_angle` the
# full cone angle, and rings are described by the gear that fills the hole.
GEARS = {
    # tests/gear_cases.py
    "herringbone_z6_sharp": (
        "HelicalGear",
        dict(
            number_of_teeth=6, helix_angle=PI / 4, addendum_coefficient=SHARP_HEIGHT,
            dedendum_coefficient=SHARP_HEIGHT, profile_shift=0.25, tip_truncation=0,
            enable_undercut=True, height=4, herringbone=True,
        ),
    ),
    "spur_z10_shift_truncated": (
        "SpurGear",
        dict(number_of_teeth=10, profile_shift=0.8, tip_truncation=0.1, height=2),
    ),
    "spur_z35": ("SpurGear", dict(number_of_teeth=35, height=4)),
    "helical_z3_worm_approx": (
        "HelicalGear",
        dict(number_of_teeth=3, helix_angle=PI / 2 * 0.85, height=20, z_anchor=0.5),
    ),
    "ring_z120_fillets": (
        "SpurRingGear",
        dict(number_of_teeth=120, root_fillet=0.2, tip_fillet=0.1, height=4),
    ),
    "bevel_z16_undercut": (
        "BevelGear",
        dict(
            number_of_teeth=16, cone_angle=PI / 2, enable_undercut=True, root_fillet=0,
            height=2,
        ),
    ),
    "bevel_z16_sharp_root": (
        "BevelGear",
        dict(
            number_of_teeth=16, cone_angle=PI / 2, enable_undercut=False, root_fillet=0,
            height=2,
        ),
    ),
    "bevel_z16_fillets": (
        "BevelGear",
        dict(
            number_of_teeth=16, cone_angle=PI / 2, enable_undercut=False,
            root_fillet=0.2, tip_fillet=0.1, height=2,
        ),
    ),
    "bevel_z60_flat": (
        "BevelGear",
        dict(number_of_teeth=60, cone_angle=2 * np.arctan2(60, 12), height=4),
    ),
    "bevel_z12_pinion": (
        "BevelGear",
        dict(number_of_teeth=12, cone_angle=2 * np.arctan2(12, 60), height=4),
    ),
    "cycloid_z18": ("CycloidGear", dict(number_of_teeth=18, height=2)),
    "cycloid_z3_roots": (
        "CycloidGear",
        dict(
            number_of_teeth=3, inside_cycloid_coefficient=1 / 6,
            outside_cycloid_coefficient=1 / 6, addendum_coefficient=0.55,
            dedendum_coefficient=0.55, tip_truncation=0, root_fillet=0, tip_fillet=0,
            height=4,
        ),
    ),
    # other parameters: undercut, module, shift, fillets, helix, steep cones
    "spur_z8_undercut": (
        "SpurGear", dict(number_of_teeth=8, height=5, enable_undercut=True),
    ),
    "spur_shift": (
        "SpurGear", dict(number_of_teeth=12, height=5, module=2, profile_shift=-0.2),
    ),
    "spur_fillets": (
        "SpurGear",
        dict(
            number_of_teeth=20, height=5, enable_undercut=False, root_fillet=0.3,
            tip_fillet=0.1,
        ),
    ),
    "spur_z12_fillets": (
        "SpurGear",
        dict(
            number_of_teeth=12, height=5, enable_undercut=False, root_fillet=0.3,
            tip_fillet=0.1,
        ),
    ),
    "helical_undercut": (
        "HelicalGear",
        dict(number_of_teeth=9, height=8, helix_angle=-0.6, enable_undercut=True),
    ),
    "helical_shift": (
        "HelicalGear",
        dict(
            number_of_teeth=12, height=10, profile_shift=0.2, module=2, helix_angle=0.4
        ),
    ),
    "helical_fillet": (
        "HelicalGear",
        dict(
            number_of_teeth=20, height=10, enable_undercut=False, module=2,
            helix_angle=0.4, root_fillet=0.3 * np.cos(0.4),
        ),
    ),
    "ring_shift": (
        "SpurRingGear",
        dict(number_of_teeth=60, module=2, height=10, profile_shift=0.2),
    ),
    "ring_helical": (
        "HelicalRingGear",
        dict(
            number_of_teeth=60, module=2, height=10, profile_shift=-0.2, helix_angle=0.4
        ),
    ),
    "ring_helical_fillets": (
        "HelicalRingGear",
        dict(
            number_of_teeth=40, height=5, helix_angle=0.3, root_fillet=0.2,
            tip_fillet=0.1, tip_truncation=0,
        ),
    ),
    "bevel_module": (
        "BevelGear",
        dict(number_of_teeth=30, module=1.5, height=3, enable_undercut=False),
    ),
    "bevel_wide_cone": (
        "BevelGear",
        dict(
            number_of_teeth=16, cone_angle=0.8 * PI, enable_undercut=False,
            root_fillet=0, tip_truncation=0, height=2,
        ),
    ),
}  # fmt: skip

RACKS = {
    "rack_odd": ("InvoluteRack", dict(number_of_teeth=7, height=3)),
    "rack_even": ("InvoluteRack", dict(number_of_teeth=8, height=6, module=2)),
    "rack_fillets": (
        "InvoluteRack",
        dict(number_of_teeth=6, height=2, root_fillet=0.3, tip_fillet=0.1),
    ),
    "rack_angle": (
        "InvoluteRack",
        dict(
            number_of_teeth=3, height=2, pressure_angle=0.4, dedendum_coefficient=1.4
        ),
    ),
    "rack_helical": (
        "HelicalRack",
        dict(number_of_teeth=7, height=6, module=2, helix_angle=0.4),
    ),
    "rack_herringbone": (
        "HelicalRack",
        dict(
            number_of_teeth=7, height=6, module=2, helix_angle=0.4, herringbone=True
        ),
    ),
}  # fmt: skip

# name: class in gearteeth.py, number of teeth, half cone angle
FLANKS = {
    f"{kind}_z{z}_{gamma:.2f}": (cls, z, gamma)
    for kind, cls, sizes in (
        ("involute", "InvoluteTooth", [(20, 0), (20, 0.4), (8, 0.6), (31, -0.5)]),
        (
            "involute_undercut",
            "InvoluteUndercutTooth",
            [(6, 0), (8, 0), (16, 0), (6, 0.6), (8, 0.6), (12, 1.0)],
        ),
        (
            "octoid",
            "OctoidTooth",
            [(8, 0.3), (8, 0.6), (16, PI / 4), (8, 1.0), (12, 1.4)],
        ),
        ("octoid_undercut", "OctoidUndercutTooth", [(6, 0.6), (8, 0.6), (16, 0.3)]),
        ("cycloid", "CycloidTooth", [(20, 0), (12, 0), (20, 0.4)]),
    )
    for z, gamma in sizes
}


def rounded(values):
    """Return numbers or arrays as (nested lists of) rounded floats."""
    return np.round(np.asarray(values, dtype=float), DECIMALS).tolist()


# --- in the process that runs the old package -------------------------------------


def measure_solid(part) -> dict:
    box = part.bounding_box()
    return {
        "volume": rounded(part.volume),
        "n_faces": len(part.faces()),
        "bbox_min": rounded(list(box.min)),
        "bbox_max": rounded(list(box.max)),
    }


def measure_profiles(gear) -> list[dict]:
    core = gear.gearcore
    t = np.linspace(0, 1, N_POINTS)
    profiles = []
    for w in np.linspace(0, 1, N_LEVELS):
        profile = core.curve_gen_at_z(gear.p2z(w))
        points = core.transform(profile.transform(profile.profile(t)))
        profiles.append({"w": float(w), "points": rounded(points)})
    return profiles


def location(loc) -> dict:
    return {
        "position": rounded(list(loc.position)),
        "orientation": rounded(list(loc.orientation)),
    }


def measure_gear(gear) -> dict:
    return {
        "profiles": measure_profiles(gear),
        "solid": measure_solid(gear.build_part()),
        "radii": {
            "pitch": rounded(gear.pitch_radius),
            "addendum": rounded(gear.addendum_radius),
            "dedendum": rounded(gear.dedendum_radius),
        },
        "locations": {
            "center_bottom": location(gear.center_location_bottom),
            "center_top": location(gear.center_location_top),
            "face_bottom": location(gear.face_location_bottom),
            "face_top": location(gear.face_location_top),
        },
    }


def measure_flanks(pgw) -> dict:
    """Points of the bare tooth sides. The parameters are repeated in the test."""
    from py_gearworks import gearteeth
    from py_gearworks.base_classes import ToothLimitParam

    flanks = {}
    for name, (cls, z, gamma) in FLANKS.items():
        r = z / 2
        kwargs = dict(
            pitch_intersect_angle=PI / 4 / r, pitch_radius=r, cone_angle=2 * gamma
        )
        if cls == "CycloidTooth":
            kwargs |= dict(rc_in_coeff=0.4, rc_out_coeff=0.3)
        else:
            kwargs["pressure_angle"] = np.radians(20)
        if "Undercut" in cls:
            kwargs |= dict(
                ref_limits=ToothLimitParam(h_a=1.0, h_d=1.25, h_o=2.25),
                pitch_angle=2 * PI / z,
            )
        tooth = getattr(gearteeth, cls)(**kwargs)
        if cls == "InvoluteTooth":
            curve = tooth.generate_involute_curve()[1]
        elif cls == "OctoidTooth":
            curve = tooth.generate_octoid_curve()
        else:
            curve = tooth.generate_tooth_curve()
        flanks[name] = rounded(curve(np.linspace(0, 1, 61)))
    return flanks


def pose(gear) -> dict:
    """Where a gear is, with its rotation about the axis included."""
    transform = gear.gearcore.transform
    turn = np.array(
        [
            [np.cos(gear.angle), -np.sin(gear.angle), 0],
            [np.sin(gear.angle), np.cos(gear.angle), 0],
            [0, 0, 1],
        ]
    )
    return {
        "center": rounded(transform.center),
        "rotation": rounded(transform.orientation @ turn),
    }


def measure_pairs(pgw) -> dict:
    """Positions after mesh_to(), of the second gear next to the first one."""
    pairs = {}
    common = dict(module=2, height=10)
    for beta in (0.0, 0.4):
        kind = "helical" if beta else "spur"
        gear_class = pgw.HelicalGear if beta else pgw.SpurGear
        rack_class = pgw.HelicalRack if beta else pgw.InvoluteRack

        def helix(angle, beta=beta):
            return dict(helix_angle=angle) if beta else {}

        for bias in (0.0, 1.0):
            gear1 = gear_class(17, profile_shift=0.3, **common, **helix(beta))
            gear2 = gear_class(31, **common, **helix(-beta))
            offset = 3.0
            gear2.mesh_to(gear1, DIRECTION, 0.05, bias, offset)
            pairs[f"{kind}_bias{bias:.0f}"] = pose(gear2)

            rack = rack_class(12, **common, **helix(beta))
            rack.mesh_to(gear1, DIRECTION, backlash=0.05, angle_bias=bias)
            pairs[f"{kind}_rack_bias{bias:.0f}"] = {
                "position": rounded(rack.position),
                "offset": rounded(rack.offset),
            }
    for degrees in (65, 90):
        shaft = np.radians(degrees)
        half = np.arctan2(17 * np.sin(shaft), 31 + 17 * np.cos(shaft))
        gear1, gear2 = (
            pgw.BevelGear(z, module=2, height=8, cone_angle=2 * angle)
            for z, angle in ((17, half), (31, shaft - half))
        )
        gear2.mesh_to(gear1, DIRECTION)
        pairs[f"bevel_{degrees}"] = pose(gear2)

    gear1 = pgw.SpurGear(20, module=2, profile_shift=0.3)
    gear2 = pgw.SpurGear(40, module=2)
    gear2.mesh_to(gear1, backlash=0.05)
    pairs["spur_pair"] = pose(gear2)

    fillets = dict(root_fillet=0.1, tip_fillet=0.1)
    gear1, gear2 = (pgw.SpurGear(z, module=2, height=5, **fillets) for z in (20, 40))
    gear2.mesh_to(gear1, backlash=0.1)
    pairs["contact_ratio"] = {
        "transverse": rounded(pgw.get_contact_ratio_2D(gear1, gear2)),
        "line_of_action": rounded(
            [line.length for line in pgw.generate_line_of_action(gear1, gear2)]
        ),
    }
    return pairs


def worker(source: Path, output: Path) -> None:
    """Measure everything with the package under source, and write it."""
    sys.path.insert(0, str(source / "src"))
    warnings.filterwarnings("ignore")
    logging.disable(logging.CRITICAL)
    import build123d

    import py_gearworks as pgw

    if not Path(pgw.__file__).resolve().is_relative_to(source.resolve()):
        raise RuntimeError(f"Imported {pgw.__file__}, not the package in {source}.")
    gears = {
        name: measure_gear(getattr(pgw, cls)(**kwargs))
        for name, (cls, kwargs) in GEARS.items()
    }
    racks = {}
    for name, (cls, kwargs) in RACKS.items():
        part = getattr(pgw, cls)(**kwargs).build_part()
        corners = rounded([list(v.center()) for v in part.vertices()])
        racks[name] = {"solid": measure_solid(part), "corners": corners}
    data = {
        "meta": {"version": REFERENCE_TAG, "build123d": build123d.__version__},
        "gears": gears,
        "racks": racks,
        "pairs": measure_pairs(pgw),
        "flanks": measure_flanks(pgw),
    }
    output.write_text(json.dumps(data) + "\n", encoding="utf8")


# --- main -------------------------------------------------------------------------


def extract_reference(folder: Path) -> None:
    """Extract the source of the reference version from this repository."""
    command = ["git", "archive", REFERENCE_TAG, "src"]
    result = subprocess.run(command, cwd=REPO_ROOT, capture_output=True)
    if result.returncode:
        sys.exit(f"{result.stderr.decode()}Missing the tag? `git fetch --tags`")
    with tarfile.open(fileobj=io.BytesIO(result.stdout)) as tar:
        tar.extractall(folder, filter="data")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--worker", type=Path, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.worker:
        worker(args.worker, OUTPUT)
        return
    OUTPUT.parent.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory() as folder:
        extract_reference(Path(folder))
        subprocess.run([sys.executable, __file__, "--worker", folder], check=True)
    print(f"Wrote {OUTPUT.relative_to(REPO_ROOT)}")


if __name__ == "__main__":
    main()
