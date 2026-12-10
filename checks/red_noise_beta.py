r"""Run: .venv\Scripts\python.exe checks\red_noise_beta.py [slug ...]

Red-noise factor beta (time averaging, Winn et al. 2008) for the main sector of every planet notebook.
Stages 1-3 are re-run with the notebook Config (same data, same selection); the transit model is the saved
MCMC result in results/<planet>_s<sector>.json, so nothing is refitted. Reported only: no error is changed.
beta_median_oot uses only out-of-transit residuals: if it is much lower than beta_median, the excess comes
from the transit model not matching the data in transit, not from correlated noise.
Output: results/red_noise_beta.csv
"""
import sys, time, io, json, contextlib
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import tess_pipeline as tp
from nbconfig import all_planet_configs, ROOT

BINS = (10, 15, 20, 30)
only = sys.argv[1:]
rows = []
for slug, cfg in all_planet_configs().items():
    if only and slug not in only:
        continue
    r = json.loads((ROOT / f"results/{slug}_s{cfg.sector}.json").read_text())
    for attempt in range(4):                       # MAST can time out after hours of slow responses; retry the planet
        try:
            run = tp.Run(cfg)
            with contextlib.redirect_stdout(io.StringIO()):
                run.stage1_data(plot=False); run.stage2_bls(plot=False); run.stage3_select(plot=False)
            break
        except Exception as err:
            if attempt == 3:
                raise
            print(f"{slug}: attempt {attempt + 1} failed ({type(err).__name__}); retrying in 60 s", flush=True)
            time.sleep(60)
    k, a, b, f0 = r["Rp/Rs"][0], r["a/Rs"][0], r["b"][0], r["f0"][0]
    P, T0 = r["P_d"][0], r["T0_btjd"][0]
    res = run.y - f0 * run.model(tp.phase(run.x_t, T0, P), k, a, b, P)
    bb, beta = tp.red_noise_beta(run.x_t, res, cfg.exptime, BINS)
    white = np.std(res) / np.median(run.yerr)            # unbinned scatter / pipeline flux_err
    # Same, out of transit only: separates noise from a model mismatch inside the transit
    oot = np.abs(tp.phase(run.x_t, T0, P)) > r["T14_h"] / 48 + 0.005
    _, beta_oot = tp.red_noise_beta(run.x_t[oot], res[oot], cfg.exptime, BINS)
    rows.append([slug, cfg.sector, len(res), white] + [bb.get(x, np.nan) for x in BINS] + [beta, beta_oot])
    print(f"{slug:9s} S{cfg.sector:<3d} N={len(res):6d} | scatter/flux_err {white:4.2f} | beta "
          + " ".join(f"{bb.get(x, np.nan):4.2f}" for x in BINS) + f" | median {beta:4.2f} | out of transit {beta_oot:4.2f}", flush=True)

if not only:
    hdr = "planet,sector,n_points,scatter_over_fluxerr," + ",".join(f"beta_{x}min" for x in BINS) + ",beta_median,beta_median_oot"
    with open(ROOT / "results/red_noise_beta.csv", "w") as fh:
        fh.write(hdr + "\n")
        for row in rows:
            fh.write(f"{row[0]},{row[1]},{row[2]}," + ",".join(f"{v:.3f}" for v in row[3:]) + "\n")
    print("Saved results/red_noise_beta.csv")
