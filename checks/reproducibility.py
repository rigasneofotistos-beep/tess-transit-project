r"""Run: .venv\Scripts\python.exe checks\reproducibility.py [git-ref]

After re-executing the planet notebooks from a clean kernel, compare every results file with the committed
version (default ref HEAD). Numbers must agree to rounding: the pipeline is seeded, so any difference means
hidden state or a non-deterministic step. Keys that exist only in the new files (added later to Stage 7,
e.g. beta_red) are listed, not compared.
"""
import sys, json, subprocess, io
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
GIT = r"C:\Program Files\Git\cmd\git.exe"
ref = sys.argv[1] if len(sys.argv) > 1 else "HEAD"


def committed(path):
    return subprocess.run([GIT, "show", f"{ref}:{path}"], cwd=ROOT, capture_output=True, check=True).stdout.decode()


def flat(d, pre=""):
    out = {}
    for k, v in d.items():
        if isinstance(v, dict):
            out.update(flat(v, pre + k + "."))
        elif isinstance(v, list) and all(isinstance(x, (int, float)) for x in v):
            for i, x in enumerate(v):
                out[f"{pre}{k}[{i}]"] = x
        else:
            out[pre + k] = v
    return out


worst, new_keys, n = 0.0, set(), 0
for f in sorted((ROOT / "results").glob("*.json")):
    rel = f"results/{f.name}"
    try:
        old = flat(json.loads(committed(rel)))
    except subprocess.CalledProcessError:
        continue
    new = flat(json.loads(f.read_text()))
    new_keys |= set(new) - set(old)
    for k, v in old.items():
        if k not in new:
            print(f"{rel}: key {k} missing"); continue
        if isinstance(v, (int, float)) and not isinstance(v, bool):
            d = abs(new[k] - v) / max(abs(v), 1e-12)
            if d > 1e-9:
                print(f"{rel}: {k} {v!r} -> {new[k]!r} (rel diff {d:.1e})")
            worst = max(worst, d)
        elif new[k] != v:
            print(f"{rel}: {k} {v!r} -> {new[k]!r}")
    n += 1
for f in sorted((ROOT / "results").glob("*_transit_times.csv")):
    rel = f"results/{f.name}"
    old = pd.read_csv(io.StringIO(committed(rel)))
    new = pd.read_csv(f)
    if old.shape != new.shape or not np.allclose(old.to_numpy(float), new.to_numpy(float), rtol=0, atol=1.5e-6):
        print(f"{rel}: differs ({len(old)} -> {len(new)} rows)")
    n += 1
print(f"Compared {n} files; largest relative difference in JSON numbers {worst:.1e}")
print("Keys only in the new files:", sorted(new_keys) or "none")
