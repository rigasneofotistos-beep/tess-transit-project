r"""Run: .venv\Scripts\python.exe checks\timing_sensitivity.py

How robust is a period change found with literature + TESS times? A sensitivity test only: the published
result keeps every point. Variants:
  1. as published (all points, quoted errors)
  2. errors of every point inflated by sqrt(reduced chi2) of the quadratic fit (dP/dt error and the chi2 part
     of dBIC rescaled; the ln(n) penalty is unchanged)
  3. without points > 5 sigma from the quadratic (only to see whether a few points drive the result)
  4. literature times only (no TESS)
"""
import sys, io, contextlib
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import tess_pipeline as tp

ROOT = Path(__file__).resolve().parents[1]
LIT = "data/literature/ivshina_winn2022_table4.csv"
PLANETS = {"wasp-19": "WASP-019", "wasp-4": "WASP-004", "wasp-12": "WASP-012", "wasp-43": "WASP-043", "hat-p-12": "HAT-P-12",
           "tres-1": "TrES-1", "hat-p-20": "HAT-P-20", "wasp-36": "WASP-036", "wasp-3": "WASP-003",
           "wasp-28": "WASP-028", "xo-3": "XO-3", "wasp-46": "WASP-046",
           "wasp-33": "WASP-033", "wasp-2": "WASP-002", "wasp-1": "WASP-001",
           "kelt-3": "KELT-03", "corot-5": "CoRoT-05", "xo-4": "XO-4",
           "ogle-tr-113": "OGLE-TR-113", "kelt-16": "KELT-16", "xo-2n": "XO-2N",
           "wasp-5": "WASP-005", "xo-5": "XO-5", "xo-1": "XO-1",
           "tres-5": "TrES-5", "ogle-tr-56": "OGLE-TR-056", "wasp-104": "WASP-104",
           "corot-2": "CoRoT-02", "wasp-11": "WASP-011",
           "hat-p-8": "HAT-P-08", "qatar-1": "Qatar-1", "hat-p-36": "HAT-P-36", "hat-p-16": "HAT-P-16",
           "wasp-10": "WASP-010", "wasp-41": "WASP-041", "hat-p-23": "HAT-P-23", "wasp-48": "WASP-048",
           "tres-3": "TrES-3", "tres-2": "TrES-2A", "hat-p-5": "HAT-P-05"}


def fit(E, T, Te):
    with contextlib.redirect_stdout(io.StringIO()):
        return tp.fit_period_change(E, T, Te, "")


only = sys.argv[1:]                 # optional: planet slugs to run, e.g. tres-1
for slug, system in PLANETS.items():
    if only and slug not in only:
        continue
    tt = np.loadtxt(ROOT / f"results/{slug}_transit_times.csv", delimiter=",", skiprows=1)
    E, T, Te = tt[:, 0], tt[:, 1], tt[:, 2]
    with contextlib.redirect_stdout(io.StringIO()):
        Tl, Tel, _ = tp.load_literature_times(LIT, system)
    P, T0 = fit(E, T, Te)["c_lin"]
    El = np.round((Tl - T0) / P)
    Ea, Ta, Tea = np.concatenate([El, E]), np.concatenate([Tl, T]), np.concatenate([Tel, Te])
    f1 = fit(Ea, Ta, Tea)
    s = np.sqrt(f1["chi2r_quad"])
    z = (Ta - np.polyval(f1["c_quad"], Ea)) / Tea
    keep = np.abs(z) <= 5
    f3 = fit(Ea[keep], Ta[keep], Tea[keep])
    f4 = fit(El, Tl, Tel)
    d, e = f1["dPdt_ms_yr"]
    print(f"\n{slug}: {len(Ea)} times ({len(El)} literature)")
    print(f"  1 as published          dP/dt = {d:6.1f} +/- {e:4.1f} ms/yr | dBIC {f1['dBIC']:7.1f} | chi2r {f1['chi2r_quad']:.2f}")
    # dBIC = dchi2 - ln(n): only the chi2 part scales with the errors, the ln(n) penalty does not
    dbic2 = (f1["dBIC"] + np.log(len(Ea))) / s**2 - np.log(len(Ea))
    print(f"  2 errors x {s:.2f}         dP/dt = {d:6.1f} +/- {e * s:4.1f} ms/yr | dBIC {dbic2:7.1f}")
    d3, e3 = f3["dPdt_ms_yr"]
    print(f"  3 without {np.sum(~keep):2d} pts > 5sig dP/dt = {d3:6.1f} +/- {e3:4.1f} ms/yr | dBIC {f3['dBIC']:7.1f} | chi2r {f3['chi2r_quad']:.2f}")
    d4, e4 = f4["dPdt_ms_yr"]
    print(f"  4 literature only       dP/dt = {d4:6.1f} +/- {e4:4.1f} ms/yr | dBIC {f4['dBIC']:7.1f} | chi2r {f4['chi2r_quad']:.2f}")
