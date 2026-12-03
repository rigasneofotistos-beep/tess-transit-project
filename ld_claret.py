r"""Quadratic limb darkening for the TESS band from Claret (2017, A&A 600, A30), table25.

ATLAS models, least-squares method (LSM), microturbulence 2 km/s. Grid file downloaded once from VizieR
(mirror vizier.cfa.harvard.edu) to data/ld/claret2017_table25_xi2.tsv.
Interpolation: linear in Teff and logg, then linear in [M/H] between the two nearest grid metallicities.

Run:  .venv\Scripts\python.exe ld_claret.py 5230 4.57 0.02
"""
import sys
from pathlib import Path
import numpy as np
from scipy.interpolate import griddata

GRID = Path(__file__).resolve().parent / "data/ld/claret2017_table25_xi2.tsv"


def _load():
    rows = []
    for line in GRID.read_text().splitlines():
        p = line.split("\t")
        if len(p) < 6 or line.startswith("#"):
            continue
        try:
            rows.append([float(x) for x in p[:6]])
        except ValueError:
            continue  # header / units / dashes
    return np.array(rows)  # logg, Teff, Z, xi, a, b


def claret2017_tess(teff, logg, feh):
    g = _load()
    zs = np.unique(g[:, 2])
    lo, hi = zs[zs <= feh].max(), zs[zs >= feh].min()
    out = []
    for z in (lo, hi):
        s = g[g[:, 2] == z]
        # Teff steps are 250 K and logg steps 0.5 here: scale so linear interpolation treats both alike
        pts = np.c_[s[:, 1] / 250.0, s[:, 0] / 0.5]
        out.append([float(griddata(pts, s[:, k], (teff / 250.0, logg / 0.5), method="linear")) for k in (4, 5)])
    w = 0.0 if hi == lo else (feh - lo) / (hi - lo)
    u1, u2 = (1 - w) * np.array(out[0]) + w * np.array(out[1])
    return round(u1, 4), round(u2, 4)


if __name__ == "__main__":
    t, g, z = map(float, sys.argv[1:4])
    print(claret2017_tess(t, g, z))
