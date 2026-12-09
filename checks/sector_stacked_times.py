r"""Run: .venv\Scripts\python.exe checks\sector_stacked_times.py ogle-tr-113

One mid-time per sector from all transits of that sector together, for targets whose single transits are too
noisy to time (signal-to-noise of a single transit of a few). Found on OGLE-TR-113 b (Tmag 14.7, CROWDSAP 0.06):
Stage 8 timed single transits of Sector 90 ~160 min away from the prediction, which made a spurious
"period change" (dBIC 147).

Method (independent of the per-transit times of Stage 8):
  1. linear ephemeris from the published times only (Ivshina & Winn 2022 table, BJD_TDB rows);
  2. each sector: normalise PDCSAP, flatten with the same window as the notebook, masking +/-0.25 d around every
     predicted transit (wider than any shift scanned, so the flattening cannot erase a shifted transit);
  3. chi2 scan of one common shift (coarse +/-0.2 d, then fine 0.9 s steps) of the fixed MCMC shape (results/<slug>_s<main>.json) over all
     transits of the sector; error = half-width of the delta-chi2 = 1 interval, times sqrt(reduced chi2) when
     above 1 (flux_err too small, e.g. XO-2N: scatter/flux_err 1.68), times the red-noise beta of the main sector.
The shift is the sector's mean offset (O - C) from the published ephemeris. A test of the ephemeris, not a fit
of the transit shape. Output: results/<slug>_sector_stacked_times.csv
"""
import sys, json, warnings
from pathlib import Path
warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
import lightkurve as lk
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import tess_pipeline as tp
from nbconfig import all_planet_configs

ROOT = Path(__file__).resolve().parents[1]
for slug in sys.argv[1:]:
    cfg = all_planet_configs()[slug]
    res = json.loads((ROOT / f"results/{slug}_s{cfg.sector}.json").read_text())
    k, a, b = res["Rp/Rs"][0], res["a/Rs"][0], res["b"][0]
    beta = res.get("beta_red", 1.0)
    T, Te, _ = tp.load_literature_times(cfg.literature_times, cfg.literature_system)
    P0 = cfg.lit_P[0]
    E = np.round((T - T[0]) / P0)
    A = np.vstack([np.ones_like(E), E]).T
    W = 1 / Te ** 2
    cov = np.linalg.inv(A.T @ (A * W[:, None]))
    T0, P = cov @ A.T @ (W * T)
    print(f"{slug}: published ephemeris T0 = {T0:.5f} BTJD, P = {P:.8f} +/- {np.sqrt(cov[1, 1]):.1e} d "
          f"({len(T)} times) | shape k = {k:.4f}, a/Rs = {a:.2f}, b = {b:.2f} | beta = {beta:.2f}")
    rows = []
    sectors = [s for s in sorted(set(lk.search_lightcurve(cfg.target, mission="TESS", author="SPOC",
                                                          exptime=cfg.exptime).table["sequence_number"]))]
    for s in sectors:
        lc = lk.search_lightcurve(cfg.target, mission="TESS", author="SPOC", exptime=cfg.exptime,
                                  sector=s).download(flux_column=cfg.flux_column).remove_nans().normalize()
        t, f, e = lc.time.value, lc.flux.value, lc.flux_err.value
        ep = np.round((t - T0) / P)
        ph = t - T0 - ep * P
        fl = lc.flatten(window_length=cfg.window_length, mask=np.abs(ph) < 0.25).flux.value
        sel = np.abs(ph) < 0.3
        def chi2(shifts):
            return np.array([np.sum(((fl[sel] - tp.transit_model(ph[sel] - d, k, a, b, P, cfg.u1, cfg.u2)) / e[sel]) ** 2)
                             for d in shifts])
        coarse = np.arange(-0.2, 0.2, 0.0005)                 # find the minimum, then a fine scan around it
        c0 = coarse[np.argmin(chi2(coarse))]
        shifts = c0 + np.arange(-0.006, 0.006, 0.00001)       # 0.9 s steps, wider than the interval of faint targets
        chi = chi2(shifts)
        chi_flat = np.sum(((fl[sel] - 1) / e[sel]) ** 2)
        j = np.argmin(chi)
        inside = shifts[chi <= chi[j] + 1]
        chi_r = chi[j] / (sel.sum() - 1)
        err = (inside.max() - inside.min()) / 2 * np.sqrt(max(chi_r, 1)) * beta
        Em = np.median(ep[sel])
        pred = np.sqrt(cov[0, 0] + 2 * Em * cov[0, 1] + Em ** 2 * cov[1, 1])
        n_tr = len(np.unique(ep[sel]))
        rows.append(dict(sector=s, n_transits=n_tr, mid_epoch=Em, shift_min=shifts[j] * 1440, err_min=err * 1440,
                         pred_sigma_min=pred * 1440, dchi2_transit_vs_flat=chi_flat - chi[j]))
        print(f"  S{s}: {n_tr} transits | O - C = {shifts[j] * 1440:+.1f} +/- {err * 1440:.1f} min "
              f"(prediction 1 sigma {pred * 1440:.1f} min) | transit vs no transit: dchi2 = {chi_flat - chi[j]:.0f}")
    out = pd.DataFrame(rows)
    z = out.shift_min / np.hypot(out.err_min, out.pred_sigma_min)
    print(f"  chi2 of O - C = 0 over {len(out)} sectors: {np.sum(z ** 2):.1f} (dof {len(out)})")
    out.to_csv(ROOT / f"results/{slug}_sector_stacked_times.csv", index=False, float_format="%.4f")
    print(f"  Saved results/{slug}_sector_stacked_times.csv")
