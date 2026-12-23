# Homogeneous TESS transit times of 40 hot Jupiters — catalogue v1.0

Mid-transit times measured from TESS 120-s SPOC light curves (2018–2026) with one pipeline (`tess_pipeline.py`,
frozen at tag `v1.0`), for every planet that meets fixed data-quality criteria (`selection/CRITERIA.md`), plus
six planets chosen earlier from the literature. Built by `catalogue/build_catalogue.py`, which only collects the
results of the planet notebooks; it fits nothing.

## Files

| File | Content |
|---|---|
| `tess_transit_times_v1.0.csv` | One row per TESS transit time |
| `planets_v1.0.csv` | One row per planet: selection, transit shape, TESS ephemeris, timing fits, checks |

### `tess_transit_times_v1.0.csv`

| Column | Meaning |
|---|---|
| `planet` | Planet name |
| `epoch` | Transit number; 0 = first timed transit of the shape sector (`planets_v1.0.csv: shape_sector`) |
| `sector` | TESS sector |
| `t_mid_bjd_tdb` | Mid-transit time, BJD_TDB (= SPOC BTJD + 2457000) |
| `err_d`, `err_s` | 1σ error, days and seconds, as measured (see "Errors") |
| `flag` | `ok`, or `unreliable_single_transit` (OGLE-TR-113 b) |

### `planets_v1.0.csv` (main columns)

| Column | Meaning |
|---|---|
| `selected_by`, `draw_order`, `cell` | `literature` (6 planets, chosen before the rule existed) or `draw` (34, by rule, in this order); period × host-Teff cell |
| `host_teff_K`, `tmag`, `crowdsap_main` | Host temperature (NASA Exoplanet Archive), TESS magnitude, SPOC crowding metric in the shape sector |
| `shape_sector`, `Rp/Rs`, `a/Rs`, `b`, `i [deg]` (+ `_err`) | MCMC transit shape in the first 120-s sector, quadratic limb darkening fixed (Claret 2017) |
| `lit_*`, `lit_ref` | The literature values the shape was compared with |
| `T0_tess_bjd_tdb`, `P_tess_d` (+ `_err`) | Weighted linear ephemeris from the TESS times only |
| `dPdt_tess_ms_yr`, `dBIC_tess` | Quadratic ephemeris, TESS times only |
| `dPdt_all_ms_yr`, `dBIC_all`, `chi2r_lin_all`, `n_all`, `baseline_all_yr` | Same, TESS + published times (Ivshina & Winn 2022 compilation; BJD_TDB/BJD_TT rows) |
| `beta_red` | Red-noise β of the shape-sector residuals (Winn et al. 2008), reported only |
| `inj_time_pull_std` | Std of (recovered − injected)/error for transits injected into the real light curve |
| `status` | `ok`, `unreliable_single_transit` (OGLE-TR-113 b) or `not_detected` (OGLE-TR-56 b) |

ΔBIC = BIC(linear) − BIC(quadratic); > 10 was fixed in advance as strong evidence for a changing period.

## Errors

The errors are those of the per-transit fit, scaled by √χ²r of that transit when above 1. **They are not
inflated further.** Injection-recovery on the real TESS noise shows the times are unbiased (mean pull +0.02 over
1800 injected transits) but the errors are about 20% too small when pooled over all planets, with a large
planet-to-planet spread (pull std 0.73–2.37; WASP-33 b, a pulsating host, is the outlier). Each planet's pull std
is given in `inj_time_pull_std`, so users can scale the errors of that planet if they choose.

## Known caveats (details per planet in the main README)

- **OGLE-TR-113 b:** single transits have S/N of a few (Tmag 14.7, CROWDSAP 0.06). The per-transit times are
  kept but flagged; sector-stacked times are in `results/ogle-tr-113_sector_stacked_times.csv`.
- **OGLE-TR-56 b:** not detected in TESS; no times.
- **Published times:** the `*_all` fits use a literature compilation that contains errors. Example: one TrES-3 b
  entry is 0.44 P off. Several planets have χ²r > 2 with the published times; see the timing-sensitivity table.
- **Period changes:** WASP-12 b decays (−31 ± 1 ms/yr, used as validation). WASP-4 b shows a decreasing period
  (−4.8 ± 0.3 ms/yr, ΔBIC 260), cause disputed in the literature. No other period change is claimed. Large ΔBIC
  values for WASP-46 b, CoRoT-2 b, WASP-10 b, Qatar-1 b, XO-3 b and others are traced in the main README to
  underestimated published errors, offsets between eras or single points (XO-3 b: one Spitzer time at 18σ).
- WASP-18 b, the pipeline pilot, is analysed for transit shape only and is not in this catalogue.

## Reproduce

```
.venv\Scripts\python.exe -m pytest -q
# re-execute every notebook in planets/ (seeded), then
.venv\Scripts\python.exe checks\reproducibility.py v1.0
.venv\Scripts\python.exe catalogue\build_catalogue.py
```
