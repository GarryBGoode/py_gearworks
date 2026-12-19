"""Run py_gearworks examples headless and fingerprint their geometry.

Driver:  python run_examples.py --python PY --examples DIR --out OUT.json [--only SUBSTR]
Child:   python run_examples.py --child JOB --examples DIR
Each job runs in its own subprocess (with the working dir set to a scratch dir,
since some examples write files). ocp_vscode is replaced by a recording stub.
"""

import argparse
import ast
import json
import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCRIPTS = [
    "readme_example.py",
    "build123d_example.py",
    "build123d_crescent_gearpump.py",
    "straight_tooth_bevel_hirth_thing.py",
    "gear_animation.py",
    "gear_animation_spur_contact.py",
    "planetary_drives.py",
    "split_ring_planetary.py",
    "hypoid_attempt.py",
]


def jobs(examples: Path):
    tree = ast.parse((examples / "examples.py").read_text(encoding="utf-8"))
    funcs = [n.name for n in tree.body if isinstance(n, ast.FunctionDef)]
    return [f"examples.py::{f}" for f in funcs] + SCRIPTS


def fingerprint(obj, depth=0, out=None):
    if out is None:
        out = []
    if depth > 6 or len(out) > 200:
        return out
    if hasattr(obj, "wrapped") and hasattr(obj, "faces"):
        if obj.wrapped is None:
            out.append({"type": type(obj).__name__, "null": True})
            return out
        bb = obj.bounding_box()
        rec = {
            "type": type(obj).__name__,
            "faces": len(obj.faces()),
            "edges": len(obj.edges()),
            "area": round(obj.area, 3),
            "bbox": [round(v, 3) for v in (*bb.min, *bb.max)],
        }
        try:
            rec["volume"] = round(obj.volume, 3)
        except Exception:
            pass
        try:
            rec["valid"] = bool(obj.is_valid)
        except Exception:
            pass
        out.append(rec)
        return out
    if isinstance(obj, dict):
        for v in obj.values():
            fingerprint(v, depth + 1, out)
    elif isinstance(obj, (list, tuple, set)):
        for v in obj:
            fingerprint(v, depth + 1, out)
    elif hasattr(obj, "part_transformed"):
        fingerprint(obj.part_transformed, depth + 1, out)
    else:
        out.append({"type": type(obj).__name__})
    return out


def child(job: str, examples: Path):
    import importlib.util
    import runpy
    import warnings

    sys.path.insert(0, str(HERE / "stub"))
    sys.path.insert(1, str(examples))
    import ocp_vscode

    t0 = time.time()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        if "::" in job:
            fname, func = job.split("::")
            spec = importlib.util.spec_from_file_location("ex_mod", examples / fname)
            mod = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(mod)
            ret = getattr(mod, func)()
            shown = [ret] if ret is not None else []
            shown += ocp_vscode.SHOWN
        else:
            runpy.run_path(str(examples / job), run_name="__main__")
            shown = ocp_vscode.SHOWN
    elapsed = time.time() - t0
    import build123d

    result = {
        "time": round(elapsed, 2),
        "build123d": f"{build123d.__version__} @ {Path(build123d.__file__).parent}",
        "OCP_loaded": "OCP" in sys.modules,
        "nanocct_loaded": "nanocct" in sys.modules,
        "warnings": sorted({f"{w.category.__name__}: {str(w.message)[:120]}" for w in caught}),
        "shapes": fingerprint(shown),
    }
    print("@@RESULT@@" + json.dumps(result))


def driver(args):
    examples = Path(args.examples).resolve()
    workdir = Path(args.out).resolve().parent / "work"
    workdir.mkdir(parents=True, exist_ok=True)
    results = {}
    for job in jobs(examples):
        if args.only and args.only not in job:
            continue
        t0 = time.time()
        try:
            proc = subprocess.run(
                [args.python, str(Path(__file__).resolve()), "--child", job,
                 "--examples", str(examples)],
                cwd=workdir, capture_output=True, text=True, timeout=args.timeout,
                env={**os.environ, "PYTHONPATH": args.pythonpath or ""},
            )
            line = [l for l in proc.stdout.splitlines() if l.startswith("@@RESULT@@")]
            if proc.returncode == 0 and line:
                res = json.loads(line[-1][len("@@RESULT@@"):])
                res["status"] = "ok"
            else:
                res = {"status": "error", "returncode": proc.returncode,
                       "stderr_tail": proc.stderr.strip().splitlines()[-15:]}
        except subprocess.TimeoutExpired:
            res = {"status": "timeout"}
        res["wall"] = round(time.time() - t0, 1)
        results[job] = res
        print(f"{res['status']:8s} {res['wall']:7.1f}s  {job}", flush=True)
        Path(args.out).write_text(json.dumps(results, indent=1), encoding="utf-8")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--python")
    p.add_argument("--examples", required=True)
    p.add_argument("--out")
    p.add_argument("--only")
    p.add_argument("--child")
    p.add_argument("--pythonpath")
    p.add_argument("--timeout", type=int, default=900)
    a = p.parse_args()
    if a.child:
        child(a.child, Path(a.examples))
    else:
        driver(a)
