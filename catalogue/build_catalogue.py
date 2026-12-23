r"""Build the v1.0 catalogue from the frozen results (no fitting here: it only collects and labels).

Run: .venv\Scripts\python.exe catalogue\build_catalogue.py

Outputs (catalogue/):
  tess_transit_times_v1.0.csv  one row per TESS transit time (Stage 8 of every planet notebook)
  planets_v1.0.csv             one row per planet: selection, shape (main sector), TESS ephemeris, timing fits, checks

Rules fixed before building (README, "Catalogue v1.0"):
  - Times and errors are exactly as measured by Stage 8. No error is inflated; the injection-recovery pull std of
    each planet is given in its own column, so users can scale the errors if they choose.
  - Nothing is removed. Times that are known not to be usable get a flag instead:
      OGLE-TR-113 b: per-transit times are not reliable (single-transit S/N of a few; see README) -> flag
      OGLE-TR-56 b:  not detected in TESS -> no times (listed in planets file only)
  - Time system: BJD_TDB (= BTJD + 2457000), as delivered by SPOC.
"""
import sys, json
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "checks"))
from nbconfig import all_planet_configs

VERSION = "1.0"
OUT = ROOT / "catalogue"
FLAGS = {"ogle-tr-113": "unreliable_single_transit"}
NOT_DETECTED = {"ogle-tr-56"}

cfgs = all_planet_configs()
sample = pd.read_csv(ROOT / "selection/sample.csv")
sample["slug"] = sample["pl_name"].str.replace(" b", "", regex=False).str.replace(" ", "").str.lower()
sample = sample.set_index("slug")
meta = pd.read_csv(ROOT / "results/tess_target_meta.csv").drop_duplicates("planet").set_index("planet")
inj = pd.read_csv(ROOT / "results/injection_recovery/summary.csv").set_index("planet")

times, planets = [], []
for slug, c in sorted(cfgs.items()):
    s = sample.loc[slug] if slug in sample.index else None
    shape = json.loads((ROOT / f"results/{slug}_s{c.sector}.json").read_text())
    row = {"planet": c.planet, "slug": slug,
           "selected_by": s["selected_by"] if s is not None else "",
           "draw_order": int(s["draw_order"]) if s is not None else -1,
           "cell": s["cell"] if s is not None else "",
           "host_teff_K": s["st_teff"] if s is not None else np.nan,
           "tmag": meta.loc[slug, "tessmag"] if slug in meta.index else np.nan,
           "crowdsap_main": meta.loc[slug, "crowdsap"] if slug in meta.index else np.nan,
           "shape_sector": c.sector, "lit_ref": c.lit_ref}
    for k in ["Rp/Rs", "a/Rs", "b", "i [deg]"]:
        row[k], row[k + "_err"] = shape[k]
        row["lit_" + k], row["lit_" + k + "_err"] = c.lit[k]
    row["beta_red"] = shape.get("beta_red", np.nan)
    row["inj_time_pull_std"] = inj.loc[slug, "time_pull_std"] if slug in inj.index else np.nan
    row["status"] = "not_detected" if slug in NOT_DETECTED else FLAGS.get(slug, "ok")

    tfile = ROOT / f"results/{slug}_transit_times.csv"
    jfile = ROOT / f"results/{slug}_timing.json"
    if slug not in NOT_DETECTED and tfile.exists():
        t = pd.read_csv(tfile)
        # TESS-only linear ephemeris (weighted), epoch 0 = first timed transit of the shape sector
        w = 1 / t.err_d.to_numpy() ** 2
        A = np.c_[np.ones(len(t)), t.epoch.to_numpy(float)]
        cov = np.linalg.inv(A.T @ (A * w[:, None]))
        p = cov @ A.T @ (w * t.t_mid_btjd.to_numpy())
        row.update(T0_tess_bjd_tdb=p[0] + 2457000.0, T0_err_d=np.sqrt(cov[0, 0]),
                   P_tess_d=p[1], P_err_d=np.sqrt(cov[1, 1]), n_tess_times=len(t),
                   n_sectors=t.sector.nunique(), first_sector=int(t.sector.min()), last_sector=int(t.sector.max()))
        for _, r in t.iterrows():
            times.append({"planet": c.planet, "epoch": int(r.epoch), "sector": int(r.sector),
                          "t_mid_bjd_tdb": round(r.t_mid_btjd + 2457000.0, 6), "err_d": r.err_d,
                          "err_s": round(r.err_d * 86400, 1), "flag": FLAGS.get(slug, "ok")})
        if jfile.exists():
            j = json.loads(jfile.read_text())
            for part in ["tess", "all"]:
                if part in j:
                    row[f"dPdt_{part}_ms_yr"], row[f"dPdt_{part}_err"] = j[part]["dPdt_ms_yr"]
                    row[f"dBIC_{part}"] = j[part]["dBIC"]
                    row[f"chi2r_lin_{part}"] = j[part]["chi2r_lin"]
                    row[f"n_{part}"] = j[part]["n"]
                    row[f"baseline_{part}_yr"] = j[part]["baseline_yr"]
    planets.append(row)

T = pd.DataFrame(times).sort_values(["planet", "epoch"])
P = pd.DataFrame(planets).sort_values(["draw_order", "planet"])
T.to_csv(OUT / f"tess_transit_times_v{VERSION}.csv", index=False)
P.to_csv(OUT / f"planets_v{VERSION}.csv", index=False, float_format="%.8g")
print(f"{len(P)} planets ({(P.status == 'ok').sum()} ok, {(P.status != 'ok').sum()} flagged) | "
      f"{len(T)} TESS times ({(T.flag == 'ok').sum()} ok) | sectors {T.sector.min()}-{T.sector.max()}")
print(f"TESS time span: {T.t_mid_bjd_tdb.min():.1f} - {T.t_mid_bjd_tdb.max():.1f} BJD_TDB")
