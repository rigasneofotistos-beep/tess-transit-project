"""Read the Config of a planet notebook, so check scripts use exactly the notebook's choices (one source of truth)."""
import json
from pathlib import Path
import numpy as np
import tess_pipeline as tp

ROOT = Path(__file__).resolve().parents[1]


def notebook_config(nb):
    """Execute the notebook cell that builds tp.Config(...) and return the Config (Run is not created)."""
    cells = json.loads(Path(nb).read_text(encoding="utf-8"))["cells"]
    src = [''.join(c["source"]) for c in cells if c["cell_type"] == "code" and "tp.Config(" in ''.join(c["source"])]
    if len(src) != 1:
        raise ValueError(f"{nb}: expected one Config cell, found {len(src)}")
    code = "\n".join(l for l in src[0].splitlines() if not l.strip().startswith("run = "))
    ns = {"tp": tp, "np": np}
    exec(code, ns)
    return ns["cfg"]


def all_planet_configs():
    """{slug: Config} for every notebook in planets/."""
    out = {}
    for nb in sorted((ROOT / "planets").glob("*.ipynb")):
        cfg = notebook_config(nb)
        out[cfg.slug] = cfg
    return out
