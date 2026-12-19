"""Compare two run_examples.py result files: python compare.py A.json B.json"""

import json
import math
import sys

a_path, b_path = sys.argv[1], sys.argv[2]
A = json.load(open(a_path, encoding="utf-8"))
B = json.load(open(b_path, encoding="utf-8"))
RTOL = 1e-6


def close(x, y):
    if isinstance(x, list):
        return len(x) == len(y) and all(close(p, q) for p, q in zip(x, y))
    if isinstance(x, float) or isinstance(y, float):
        return math.isclose(x, y, rel_tol=RTOL, abs_tol=1e-3)
    return x == y


total_a = total_b = 0.0
print(f"{'job':45s} {'A':>6s} {'B':>6s} {'tA':>6s} {'tB':>6s}  shapes  geometry")
for job in A:
    a, b = A[job], B.get(job, {"status": "missing"})
    line = f"{job:45s} {a['status']:>6s} {b['status']:>6s}"
    if a["status"] == "ok" and b["status"] == "ok":
        total_a += a["time"]
        total_b += b["time"]
        sa, sb = a["shapes"], b["shapes"]
        diffs = []
        if len(sa) != len(sb):
            diffs.append(f"count {len(sa)} vs {len(sb)}")
        for i, (p, q) in enumerate(zip(sa, sb)):
            for k in set(p) | set(q):
                if not close(p.get(k), q.get(k)):
                    diffs.append(f"#{i}.{k}: {p.get(k)} vs {q.get(k)}")
        geo = "identical" if not diffs else "DIFF " + "; ".join(diffs[:4])
        line += f" {a['time']:6.1f} {b['time']:6.1f}  {len(sa):6d}  {geo}"
        if a["warnings"] != b["warnings"]:
            line += f"\n{'':45s} warnings A={a['warnings']} B={b['warnings']}"
    else:
        for side, r in (("A", a), ("B", b)):
            if r["status"] != "ok":
                line += f"\n    {side}: " + "\n    ".join(r.get("stderr_tail", [])[-6:])
    print(line)
print(f"\nsum of in-process times: A={total_a:.1f}s B={total_b:.1f}s")
