r"""Run: .venv\Scripts\python.exe checks\forced_depth.py ogle-tr-56

Is the transit there at all? For targets where the notebook's own detection (BLS, Stage 2) failed, so that its
shape, period and times are not usable. Found on OGLE-TR-56 b (Tmag 15.4, CROWDSAP 0.007): after the SPOC
crowding correction one 2-min point scatters by ~60% of the flux against a ~1% transit, and BLS returned noise.

Method (uses nothing from the notebook's fits):
  1. linear ephemeris from the published times only (Ivshina & Winn 2022 table, BJD_TDB rows), as in
     sector_stacked_times.py; its 1-sigma error propagated to each sector is printed;
  2. each sector: normalise PDCSAP, flatten with the notebook's window, masking +/-0.25 d around every
     predicted transit;
  3. fixed literature shape (Config lit: Rp/Rs, a/Rs, b; fixed limb darkening) at the predicted times;
     weighted linear least squares of flux = f0 + A * (model - 1) over |phase| < 0.3 d.
A = 1: the transit is seen at the published depth. A = 0: no transit. The error on A is scaled by
sqrt(reduced chi2) when that is above 1. Sectors are combined by inverse-variance weighting.
Output: results/<slug>_forced_depth.csv
"""
import sys, warnings
from pathlib import Path

import numpy as np
import pandas as pd
import lightkurve as lk

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import tess_pipeline as tp
from nbconfig import all_planet_configs

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[1]

for slug in sys.argv[1:]:
    cfg = all_planet_configs()[slug]
    run = tp.Run(cfg)
    k, a, b = cfg.lit["Rp/Rs"][0], cfg.lit["a/Rs"][0], cfg.lit["b"][0]
    T, Te, _ = tp.load_literature_times(cfg.literature_times, cfg.literature_system)
    P0 = cfg.lit_P[0]
    E = np.round((T - T[0]) / P0)
    X = np.vstack([np.ones_like(E), E]).T
    W = 1 / Te ** 2
    cov = np.linalg.inv(X.T @ (X * W[:, None]))
    T0, P = cov @ X.T @ (W * T)
    print(f"{slug}: published ephemeris T0 = {T0:.5f} BTJD, P = {P:.8f} +/- {np.sqrt(cov[1, 1]):.1e} d "
          f"({len(T)} times) | literature shape k = {k}, a/Rs = {a}, b = {b}")
    sr = run._select_target(lk.search_lightcurve(cfg.target, mission="TESS", author="SPOC", exptime=cfg.exptime))
    rows = []
    for s in sorted(set(sr.table["sequence_number"])):
        lc = run._download(s).remove_nans().normalize()
        t, f, e = lc.time.value, lc.flux.value, lc.flux_err.value
        ep = np.round((t - T0) / P)
        ph = t - T0 - ep * P
        fl = lc.flatten(window_length=cfg.window_length, mask=np.abs(ph) < 0.25).flux.value
        sel = np.abs(ph) < 0.3
        m = tp.transit_model(ph[sel], k, a, b, P, cfg.u1, cfg.u2)
        A = np.vstack([np.ones(sel.sum()), m - 1]).T
        w = 1 / e[sel] ** 2
        C = np.linalg.inv(A.T @ (A * w[:, None]))
        f0, amp = C @ A.T @ (w * fl[sel])
        chi2r = np.sum(((fl[sel] - A @ [f0, amp]) / e[sel]) ** 2) / (sel.sum() - 2)
        err = np.sqrt(C[1, 1]) * max(1.0, np.sqrt(chi2r))
        Em = np.median(ep[sel])
        eph_sig = np.sqrt(cov[0, 0] + 2 * Em * cov[0, 1] + Em ** 2 * cov[1, 1]) * 1440
        ntr = len(set(ep[sel & (np.abs(ph) < 0.04)]))
        crowd = float(lc.meta.get("CROWDSAP", np.nan))
        print(f"  Sector {s}: A = {amp:+.2f} +/- {err:.2f} ({amp / err:+.1f} sigma from 0, {(amp - 1) / err:+.1f} from 1) | "
              f"{ntr} transits | point scatter {np.std(fl[sel]) * 1e6:.0f} ppm | CROWDSAP {crowd:.4f} | "
              f"reduced chi2 {chi2r:.2f} | ephemeris 1 sigma {eph_sig:.1f} min")
        rows.append(dict(sector=s, A=amp, A_err=err, n_transits=ntr, scatter_ppm=np.std(fl[sel]) * 1e6,
                         crowdsap=crowd, chi2r=chi2r, ephemeris_sigma_min=eph_sig))
    d = pd.DataFrame(rows)
    wt = 1 / d.A_err ** 2
    Ac, Ae = np.sum(wt * d.A) / wt.sum(), 1 / np.sqrt(wt.sum())
    print(f"  Combined: A = {Ac:+.2f} +/- {Ae:.2f} ({Ac / Ae:+.1f} sigma from 0, {(Ac - 1) / Ae:+.1f} from 1)")
    d.to_csv(ROOT / f"results/{slug}_forced_depth.csv", index=False, float_format="%.6g")
    print(f"  Saved results/{slug}_forced_depth.csv")
