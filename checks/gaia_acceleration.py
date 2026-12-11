r"""Run: .venv\Scripts\python.exe checks\gaia_acceleration.py

Gaia DR4 (released 2026-12-02, 66 months) test of the "apparent period change" explanation (report only).

A distant companion accelerates the whole system. If its line-of-sight acceleration is a_r, transits arrive
with a drifting light-travel delay and the period seems to change at the rate
    dP/dt = P * a_r / c          ->   a_r needed = c * (dP/dt) / P
(e.g. WASP-4 b, dP/dt = -4.8 ms/yr, P = 1.338 d: a_r = -12 m/s/yr; WASP-12 b, -31 ms/yr: -86 m/s/yr).
Gaia measures the acceleration in the sky plane, not along the line of sight. For a companion of unknown
orientation the two are of the same order, so the test is:
  - a sky-plane acceleration of the same order as a_r needed: an orbit-induced period change is possible;
  - none detected: it is less likely, but NOT excluded (the acceleration may lie along the line of sight).
Sky-plane acceleration in m/s/yr = 4740.47 * acc [mas/yr^2] / parallax [mas]  (4.74047 km/s per mas/yr at 1 kpc).

Also read for every target: DR4 RUWE, a two-body orbit (nss_two_body_orbit), resolved pairs (nss_multiplicity),
a Gaia transit detection (vari_planetary_transit, epoch and period) and the Gaia exoplanet-candidate table.
Targets: brightest DR4 source within 3" of the TESS position (results/tess_target_meta.csv, written by
checks/gaia_neighbours.py), or of the DR3 target position if that is not cached yet. dP/dt: the all-data fit in results/<planet>_timing.json.
Output: results/gaia_dr4_acceleration.csv
"""
import sys, json, warnings
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from nbconfig import all_planet_configs, ROOT

warnings.filterwarnings("ignore")
from astroquery.gaia import Gaia

C = 299792458.0
YR = 365.25 * 86400
KAPPA = 4740.47                      # m/s per (mas/yr) per (1/mas)
INVALID_TIMING = {"ogle-tr-56", "ogle-tr-113"}   # per-transit TESS times not valid (see README)
GAIA_TO_BTJD = 2455197.5 - 2457000.0  # Gaia time is BJD(TCB) - 2455197.5; TCB vs TDB differs by < 20 s here


def q(sql, tries=6):
    """Run an ADQL query; the archive sometimes answers 'Unknown table gaiadr4...' or times out: retry."""
    import time
    for k in range(tries):
        try:
            return Gaia.launch_job(sql).get_results().to_pandas()
        except Exception as err:
            if k == tries - 1:
                raise
            print(f"   archive error ({type(err).__name__}); retry {k + 1} in 30 s", flush=True)
            time.sleep(30)


meta = pd.read_csv(ROOT / "results/tess_target_meta.csv")
dr3 = pd.read_csv(ROOT / "results/gaia_neighbours_sources.csv")
rows = []
for slug, cfg in all_planet_configs().items():
    m = meta[(meta.planet == slug) & (meta.sector == cfg.sector)]
    if not len(m):                                    # fall back to the DR3 target position (epoch 2016)
        m = dr3[(dr3.planet == slug) & dr3.is_target]
    if not len(m):
        print(f"{slug}: no position; run checks/gaia_neighbours.py first"); continue
    ra, dec = float(m.ra.iloc[0]), float(m.dec.iloc[0])
    g = q(f"""SELECT source_id, phot_g_mean_mag, parallax, parallax_error, ruwe
              FROM gaiadr4.gaia_source
              WHERE 1 = CONTAINS(POINT(ra, dec), CIRCLE({ra}, {dec}, {3 / 3600}))
              ORDER BY phot_g_mean_mag""")
    if not len(g):
        print(f"{slug}: no DR4 source within 3\""); continue
    t = ROOT / f"results/{slug}_timing.json"
    tim = json.loads(t.read_text())["all"] if t.exists() and slug not in INVALID_TIMING else None
    rows.append({"planet": slug, "source_id": int(g.source_id.iloc[0]), "G": float(g.phot_g_mean_mag.iloc[0]),
                 "parallax_mas": float(g.parallax.iloc[0]), "ruwe_dr4": float(g.ruwe.iloc[0]),
                 "n_dr4_within_3": len(g),
                 "P_d": tim["P_lin_d"][0] if tim else np.nan,
                 "dPdt_ms_yr": tim["dPdt_ms_yr"][0] if tim else np.nan,
                 "dPdt_err": tim["dPdt_ms_yr"][1] if tim else np.nan,
                 "dBIC": tim["dBIC"] if tim else np.nan})

d = pd.DataFrame(rows)
ids = ",".join(str(i) for i in d.source_id)
acc = q(f"""SELECT source_id, solution_type, significance, parallax AS plx_acc, acceleration_ra, acceleration_ra_error,
                   acceleration_dec, acceleration_dec_error FROM gaiadr4.nss_acceleration_astro WHERE source_id IN ({ids})""")
orb = q(f"""SELECT source_id, solution_type, period, period_error, semi_major_axis, significance
            FROM gaiadr4.nss_two_body_orbit WHERE source_id IN ({ids})""")
mul = q(f"SELECT source_id, number_of_pairs FROM gaiadr4.nss_multiplicity WHERE source_id IN ({ids})")
trn = q(f"""SELECT source_id, transit_reference_time, transit_period, transit_depth, transit_duration, num_in_transit
            FROM gaiadr4.vari_planetary_transit WHERE source_id IN ({ids})""")
exo = q(f"SELECT source_id, gaia_candidate_id, known_system, origin, solution_type FROM gaiadr4.gaia_exoplanet_candidates WHERE source_id IN ({ids})")

# line-of-sight acceleration that would produce the measured dP/dt
d["a_needed_m_s_yr"] = C * (d.dPdt_ms_yr * 1e-3 / YR) / (d.P_d * 86400) * YR
d["a_needed_err"] = np.abs(d.a_needed_m_s_yr * d.dPdt_err / d.dPdt_ms_yr)

d = d.merge(acc.drop_duplicates("source_id"), on="source_id", how="left")
a = np.hypot(d.acceleration_ra, d.acceleration_dec)
ea = np.hypot(d.acceleration_ra * d.acceleration_ra_error, d.acceleration_dec * d.acceleration_dec_error) / a
plx = d.plx_acc.fillna(d.parallax_mas)
d["a_sky_m_s_yr"] = KAPPA * a / plx
d["a_sky_err"] = KAPPA * ea / plx
d = d.rename(columns={"solution_type": "acc_solution", "significance": "acc_significance"})
d = d.merge(orb.rename(columns={"solution_type": "orbit_solution", "period": "orbit_period_d", "period_error": "orbit_period_err",
                                "semi_major_axis": "orbit_a", "significance": "orbit_significance"}).drop_duplicates("source_id"),
            on="source_id", how="left")
d = d.merge(mul.drop_duplicates("source_id"), on="source_id", how="left")
d = d.merge(trn.drop_duplicates("source_id"), on="source_id", how="left")
d = d.merge(exo.drop_duplicates("source_id")[["source_id", "gaia_candidate_id", "origin"]], on="source_id", how="left")

# Gaia transit epoch against our all-data linear ephemeris (first TESS time + P_lin)
oc = []
for _, r in d.iterrows():
    f = ROOT / f"results/{r.planet}_transit_times.csv"
    # only where Gaia found the same period (otherwise an alias: XO-1 0.957 d = P/4, XO-3 9.56 d = 3P)
    if np.isnan(r.transit_reference_time) or not f.exists() or abs(r.transit_period / r.P_d - 1) > 0.002:
        oc.append(np.nan); continue
    t0 = pd.read_csv(f).t_mid_btjd.iloc[0]
    tg = r.transit_reference_time + GAIA_TO_BTJD
    ph = ((tg - t0) / r.P_d + 0.5) % 1 - 0.5
    oc.append(ph * r.P_d * 1440)
d["gaia_transit_oc_min"] = oc

for _, r in d.iterrows():
    s = (f"{r.planet:12s} DR4 RUWE {r.ruwe_dr4:5.2f} | dP/dt {r.dPdt_ms_yr:7.1f} +/- {r.dPdt_err:5.1f} ms/yr (dBIC {r.dBIC:6.1f})"
         f" -> a_r needed {r.a_needed_m_s_yr:7.1f} +/- {r.a_needed_err:5.1f} m/s/yr")
    s += (f" | Gaia sky acceleration {r.a_sky_m_s_yr:6.1f} +/- {r.a_sky_err:5.1f} m/s/yr ({r.acc_solution}, signif {r.acc_significance:.1f})"
          if np.isfinite(r.a_sky_m_s_yr) else " | no Gaia acceleration solution")
    if isinstance(r.orbit_solution, str): s += f" | ORBIT {r.orbit_solution} P = {r.orbit_period_d:.1f} d"
    if np.isfinite(r.number_of_pairs): s += f" | resolved pairs {int(r.number_of_pairs)}"
    if r.n_dr4_within_3 > 1: s += f" | {int(r.n_dr4_within_3)} DR4 sources within 3\""
    if np.isfinite(r.transit_period): s += f" | Gaia transit P = {r.transit_period:.5f} d" + (f", O-C {r.gaia_transit_oc_min:+.0f} min" if np.isfinite(r.gaia_transit_oc_min) else " (alias)")
    if pd.notna(r.gaia_candidate_id):
        s += f" | Gaia exoplanet table ({r.origin})"
    print(s, flush=True)

d.to_csv(ROOT / "results/gaia_dr4_acceleration.csv", index=False, float_format="%.6g")
print("Saved results/gaia_dr4_acceleration.csv")
