r"""Run: .venv\Scripts\python.exe checks\gaia_neighbours.py [--dr4] [slug ...]

Gaia DR3 (default) or DR4 (--dr4, released 2026-12-02, 66 months of data) check of every target star (report only: no fit uses it).
For each planet notebook (main sector):
  - target RUWE (renormalised unit weight error). RUWE > 1.4 often means an unresolved companion, whose light
    would dilute the transit (k too small) without appearing in any catalogue;
  - Gaia DR3 sources within 63" (3 TESS pixels): separation, estimated TESS magnitude, and the summed flux
    of neighbours relative to the target within 21" and 42" (1 and 2 pixels);
  - SPOC CROWDSAP of the main sector: 1 - CROWDSAP is the fraction of aperture flux that SPOC attributes to
    other stars and already removes.
A large neighbour flux within 21" with CROWDSAP near 1, or RUWE > 1.4, flags the star for a closer look.
The neighbour flux ratios are UPPER LIMITS: every star inside the radius is counted in full, while SPOC uses
the real aperture and PRF (FLFRCSAP < 1: part of each star's light falls outside the aperture). A flag is a
reason to look, not a measured contamination. First case: WASP-36 (flag 5.2% vs 1 - CROWDSAP 0.7%): the
neighbours are all in the TIC (closest 4.8", Tmag 16.49 = 1.9% of the target); with the aperture, at most
~1% may be unaccounted, i.e. <= 0.5% on Rp/Rs, far below the 5% disagreement with Smith et al. (2012).
TESS magnitude from Gaia: Stassun et al. (2019), AJ 158, 138, eq. 1 (valid for -0.2 < BP-RP < 3.0).
DR4 resolves some close pairs that DR3 shows only as a high RUWE (WASP-11: companion at 0.4"); a source
other than the target within 3" is flagged. DR4 gives no RUWE for some of these targets (flagged as missing).
Output: results/gaia_neighbours.csv (one row per target), results/gaia_neighbours_sources.csv (all sources);
with --dr4: results/gaia_dr4_neighbours.csv and results/gaia_dr4_neighbours_sources.csv (DR3 files untouched)
"""
import sys, io, contextlib, warnings
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from nbconfig import all_planet_configs, ROOT
import tess_pipeline as tp

warnings.filterwarnings("ignore")
RADIUS = 63.0          # arcsec, 3 TESS pixels
DR4 = "--dr4" in sys.argv
CAT = "gaiadr4" if DR4 else "gaiadr3"
OUT = "gaia_dr4_neighbours" if DR4 else "gaia_neighbours"


def tmag_from_gaia(g, bprp):
    c = np.where(np.isfinite(bprp), np.clip(bprp, -0.2, 3.0), 0.8)      # no colour: a solar-type value
    return g - 0.00522555 * c ** 3 + 0.0891337 * c ** 2 - 0.633923 * c + 0.0324473


def gaia_cone(ra, dec, radius):
    from astroquery.gaia import Gaia
    q = f"""SELECT source_id, ra, dec, phot_g_mean_mag, bp_rp, ruwe, parallax,
            DISTANCE(POINT(ra, dec), POINT({ra}, {dec})) * 3600 AS sep_arcsec
            FROM {CAT}.gaia_source
            WHERE 1 = CONTAINS(POINT(ra, dec), CIRCLE({ra}, {dec}, {radius / 3600}))"""
    import time
    for k in range(6):                    # the archive sometimes answers 'Unknown table' or drops the connection
        try:
            return Gaia.launch_job(q).get_results().to_pandas()
        except Exception as err:
            if k == 5:
                raise
            print(f"   archive error ({type(err).__name__}); retry {k + 1} in 30 s", flush=True)
            time.sleep(30)


META = ROOT / "results/tess_target_meta.csv"     # TESS header values per target, so reruns need no MAST


def target_coords_and_crowd(cfg, slug):
    """RA_OBJ, DEC_OBJ, CROWDSAP, TESSMAG of the main sector, from the cache or from MAST (with retries)."""
    import time
    import lightkurve as lk
    cache = pd.read_csv(META) if META.exists() else pd.DataFrame(columns=["planet", "sector", "ra", "dec", "crowdsap", "tessmag"])
    hit = cache[(cache.planet == slug) & (cache.sector == cfg.sector)]
    if len(hit):
        r = hit.iloc[0]
        return float(r.ra), float(r.dec), float(r.crowdsap), float(r.tessmag)
    for attempt in range(5):
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                lc = tp.Run(cfg)._select_target(lk.search_lightcurve(cfg.target, mission="TESS", author="SPOC",
                                                                     sector=cfg.sector, exptime=cfg.exptime)).download()
            break
        except Exception as err:
            if attempt == 4:
                raise
            print(f"{slug}: MAST attempt {attempt + 1} failed ({type(err).__name__}); retrying in 60 s", flush=True)
            time.sleep(60)
    m = lc.meta
    val = (float(m["RA_OBJ"]), float(m["DEC_OBJ"]), float(m.get("CROWDSAP", np.nan)), float(m.get("TESSMAG", np.nan)))
    row = pd.DataFrame([[slug, cfg.sector, *val]], columns=["planet", "sector", "ra", "dec", "crowdsap", "tessmag"])
    pd.concat([cache, row]).to_csv(META, index=False)
    return val


only = [a for a in sys.argv[1:] if not a.startswith("--")]
rows, srcs = [], []
for slug, cfg in all_planet_configs().items():
    if only and slug not in only:
        continue
    ra, dec, crowd, tic_tmag = target_coords_and_crowd(cfg, slug)
    g = gaia_cone(ra, dec, RADIUS)
    g["tmag"] = tmag_from_gaia(g.phot_g_mean_mag.to_numpy(float), g.bp_rp.to_numpy(float))
    # target: the brightest source within 3" (TIC positions are Gaia-based, epoch differences are < 1")
    near = g[g.sep_arcsec < 3]
    it = near.phot_g_mean_mag.idxmin()
    tgt = g.loc[it]
    nb = g.drop(index=it)
    ratio = lambda r: float(np.sum(10 ** (-0.4 * (nb.tmag[nb.sep_arcsec < r] - tgt.tmag))))
    close = nb[nb.sep_arcsec < 21].sort_values("sep_arcsec")
    rows.append({"planet": slug, "sector": cfg.sector, "gaia_source_id": int(tgt.source_id),
                 "G": float(tgt.phot_g_mean_mag), "Tmag_gaia": float(tgt.tmag), "Tmag_tic": tic_tmag,
                 "ruwe": float(tgt.ruwe), "n_within_21": int(len(close)),
                 "flux_ratio_21": ratio(21), "flux_ratio_42": ratio(42), "flux_ratio_63": ratio(63),
                 "crowdsap": crowd, "one_minus_crowdsap": 1 - crowd,
                 "closest_sep": float(nb.sep_arcsec.min()) if len(nb) else np.nan,
                 "n_within_3": int((nb.sep_arcsec < 3).sum()),
                 "closest_dT": float(nb.loc[nb.sep_arcsec.idxmin(), "tmag"] - tgt.tmag) if len(nb) else np.nan})
    g["planet"] = slug; g["is_target"] = g.index == it
    srcs.append(g)
    flag = []
    if tgt.ruwe > 1.4: flag.append("RUWE > 1.4")
    if not np.isfinite(tgt.ruwe): flag.append("RUWE missing")
    if (nb.sep_arcsec < 3).any(): flag.append("source within 3\" (resolved close pair?)")
    if ratio(21) > 0.01 and crowd > 0.99: flag.append("neighbour flux > 1% within 21\" but CROWDSAP > 0.99")
    print(f"{slug:9s} RUWE {tgt.ruwe:5.2f} | Tmag {tgt.tmag:5.2f} (TIC {tic_tmag:5.2f}) | {len(close)} within 21\" "
          f"| neighbour flux/target: 21\" {ratio(21):.4f}, 42\" {ratio(42):.4f}, 63\" {ratio(63):.4f} | 1-CROWDSAP {1 - crowd:.4f}"
          + (f" | FLAG: {'; '.join(flag)}" if flag else ""), flush=True)
    # bright neighbours further out matter too: their PRF wings reach the aperture (XO-4: star at 44", dT 2.4)
    for _, s in nb[(nb.sep_arcsec >= 21) & (nb.tmag - tgt.tmag < 3)].sort_values("sep_arcsec").iterrows():
        print(f"           bright neighbour {s.sep_arcsec:5.1f}\"  dT = {s.tmag - tgt.tmag:+5.2f}")
    for _, s in close.iterrows():
        print(f"           neighbour {s.sep_arcsec:5.1f}\"  dT = {s.tmag - tgt.tmag:+5.2f}  RUWE {s.ruwe:.2f}")

if not only:
    df = pd.DataFrame(rows)
    if not DR4:
        df = df.drop(columns="n_within_3")                 # keep the published DR3 table unchanged
    df.to_csv(ROOT / f"results/{OUT}.csv", index=False, float_format="%.4f")
    pd.concat(srcs).to_csv(ROOT / f"results/{OUT}_sources.csv", index=False, float_format="%.5f")
    print(f"Saved results/{OUT}.csv and results/{OUT}_sources.csv ({CAT})")
