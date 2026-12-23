# TESS transit project

Transit analyses of hot Jupiters from public NASA TESS data, written from scratch in Python: light-curve cleaning, detrending, period search, a custom limb-darkened transit model, MCMC uncertainties and individual transit times. Each planet is compared with published analyses, and disagreements are reported, not tuned away.

## At a glance

- **41 hot Jupiters analysed**; for the 40 of the pool, 2459 individual transit times from TESS sectors 1–106 (2018–2026), all measured by one frozen pipeline ([catalogue v1.0](catalogue/README.md)).
- **Unbiased sample:** 34 of the planets were drawn by a fixed rule written before any result ([`selection/CRITERIA.md`](selection/CRITERIA.md)), not picked for being interesting.
- **Validated:** recovers the known orbital decay of WASP-12 b (−31.2 ± 0.8 ms/yr against −29.8 ± 0.9 published) and the null result of WASP-43 b.
- **Checked, not assumed:** 1800 transits injected into the real light curves and recovered, red-noise β, a second sector per planet, Gaia DR3/DR4 neighbours, a full seeded re-run that reproduces every stored number.
- **Honest results:** most large period-change signals found with published times do not survive error scaling or one-point tests; each case is traced below (established / likely / hypothesis).

**Tools:** Python 3.12, NumPy, SciPy (`curve_fit`), emcee (MCMC), lightkurve and astropy (TESS data from MAST), astroquery (Gaia), pandas, Matplotlib, Jupyter, pytest (12 tests), Git. Core code: [`tess_pipeline.py`](tess_pipeline.py) (~730 lines, 8 stages from raw light curve to transit times), 12 check scripts in [`checks/`](checks/).

![WASP-12 b O − C](figures/wasp-12/s8_multisector_oc.png)
*Orbital decay of WASP-12 b: published transit times (grey) and TESS (blue) fall on a parabola, the period shrinks by 31 ms per year. Right: TESS alone.*

| Transit model fit | Are the error bars right? |
|---|---|
| ![WASP-19 b transit fit](figures/wasp-19/s7_transit_fit.png) | ![Injection-recovery](figures/checks/injection_recovery.png) |
| WASP-19 b, one TESS sector: 2-min data, limb-darkened model from MCMC, residuals | Transits injected into real TESS noise: times unbiased, errors ~20% too small |

## All planets

| Planet | Notebook | Main result |
|---|---|---|
| [WASP-18 b](#wasp-18-b) | `01_first_lightcurve.ipynb` | Rp/Rs, a/Rs, b within 0.5σ of Deline et al. (2025) |
| [WASP-19 b](#wasp-19-b) | `03_WASP19b_pipeline.ipynb`, `planets/WASP-19b.ipynb` | TESS alone (205 times): no decay (−2.4 ± 2.8 ms/yr); with published times a period change that is not robust |
| [WASP-12 b](#wasp-12-b--validation) | `planets/WASP-12b.ipynb` | Known decay recovered: −31.2 ± 0.8 ms/yr (literature −29.8 ± 0.9) |
| [WASP-4 b](#wasp-4-b--a-period-change-cause-disputed) | `planets/WASP-4b.ipynb` | Period decreasing (−4.8 ± 0.3 ms/yr, ΔBIC 260); cause not decided by timing |
| [WASP-43 b](#wasp-43-b--the-null-test) | `planets/WASP-43b.ipynb` | No period change (−0.4 ± 0.2 ms/yr), as expected |
| [HAT-P-12 b](#hat-p-12-b--a-longer-period-32-d) | `planets/HAT-P-12b.ipynb` | No period change (−1.1 ± 3.5 ms/yr) |
| [TrES-1 b](#tres-1-b) | `planets/TrES-1b.ipynb` | Period likely decreasing (−12.9 ± 1.9 ms/yr, ΔBIC 40), but not robust (ΔBIC 6.0 with errors scaled) |
| [HAT-P-20 b](#hat-p-20-b) | `planets/HAT-P-20b.ipynb` | No period change (ΔBIC 3); TESS Rp/Rs 9% larger than Bakos et al. (2011), 6–8σ, in two sectors |
| [WASP-36 b](#wasp-36-b) | `planets/WASP-36b.ipynb` | No period change (1.2 ± 1.7 ms/yr); TESS Rp/Rs 5% smaller than Smith et al. (2012), 5σ, in two sectors |
| [WASP-3 b](#wasp-3-b) | `planets/WASP-3b.ipynb` | No period change (−0.8 ± 1.5 ms/yr); shape within 3σ of Southworth (2011) |
| [WASP-28 b](#wasp-28-b) | `planets/WASP-28b.ipynb` | No period change (−12 ± 13 ms/yr); shape agrees with Anderson et al. (2015) in Sector 70, Sector 42 is off by 2.5σ in Rp/Rs |
| [XO-3 b](#xo-3-b) | `planets/XO-3b.ipynb` | No period change from TESS and most published times; the full-set result (−26 ± 5 ms/yr, ΔBIC 21) rests on one Spitzer time (18σ); far from a published decay claim (≈ −196 ms/yr); TESS Rp/Rs 3–5% smaller than Winn et al. (2008), 4–6σ, in two sectors |
| [WASP-46 b](#wasp-46-b) | `planets/WASP-46b.ipynb` | ΔBIC 148 for an *increasing* period, driven by published times that scatter far beyond their errors; not robust (ΔBIC 5 with errors scaled) |
| [WASP-33 b](#wasp-33-b) | `planets/WASP-33b.ipynb` | Pulsating A star (reduced χ² 37 without a pulsation model); no period change (−2.2 ± 1.1 ms/yr, ΔBIC 0); Rp/Rs 4σ below a no-gravity-darkening fit of the same data, but within 1σ of three other analyses |
| [WASP-2 b](#wasp-2-b) | `planets/WASP-2b.ipynb` | No period change (4.1 ± 3.6 ms/yr); TESS Rp/Rs 2.5–3.6% smaller than Southworth et al. (2010), 3–4σ, in two sectors; an uncatalogued close companion explains only part of it |
| [WASP-1 b](#wasp-1-b) | `planets/WASP-1b.ipynb` | Shape agrees with Maciejewski et al. (2014) within 1σ in two sectors; no significant period change (ΔBIC 3.8) |
| [KELT-3 b](#kelt-3-b) | `planets/KELT-3b.ipynb` | Shape agrees with Pepper et al. (2013) within 1.1σ in two sectors; no period change (16 ± 14 ms/yr) |
| [CoRoT-5 b](#corot-5-b) | `planets/CoRoT-5b.ipynb` | Faintest target (Tmag 13.5) in a crowded field: TESS does not constrain the shape (Rp/Rs error 17× the literature); no period change |
| [XO-4 b](#xo-4-b) | `planets/XO-4b.ipynb` | Rp/Rs differs between sectors by the change in SPOC's crowding correction (a star 44″ away); ΔBIC 11 for a period change that is not robust |
| [OGLE-TR-113 b](#ogle-tr-113-b) | `planets/OGLE-TR-113b.ipynb` | 94% of the aperture light is from other stars: Rp/Rs 4–5σ above the literature; single transits too noisy to time, so the pipeline's "period change" (ΔBIC 147) is spurious; sector-stacked times show none |
| [KELT-16 b](#kelt-16-b) | `planets/KELT-16b.ipynb` | Shape agrees with Oberst et al. (2017) within 0.8σ in two sectors; dP/dt = −17 ± 8 ms/yr (2.2σ, ΔBIC 0.5): not a detection |
| [XO-2N b](#xo-2n-b) | `planets/XO-2Nb.ipynb` | Shape agrees within 1.6σ in two sectors; no period change with TESS (7.6 ± 5.5 ms/yr), against a published decay claim (−13 ± 2 ms/yr) |
| [WASP-5 b](#wasp-5-b) | `planets/WASP-5b.ipynb` | Shape agrees within 1.7σ in two sectors; no period change over 20 years (0.3 ± 1.1 ms/yr) |
| [XO-5 b](#xo-5-b) | `planets/XO-5b.ipynb` | TESS prefers a more central transit (b 0.24 vs 0.55, 1.7σ) in both sectors; no period change |
| [XO-1 b](#xo-1-b) | `planets/XO-1b.ipynb` | Rp/Rs 2.5% smaller than Torres et al. (2008) (−4.3σ, −2.0σ); weak period trend (ΔBIC 6.3) that goes away with scaled errors |
| [TrES-5 b](#tres-5-b) | `planets/TrES-5b.ipynb` | Shape agrees with Maciejewski et al. (2016) within 1.8σ in two sectors; a published time 81 min off drives a "period change" (ΔBIC 14.3) that falls below ΔBIC 10 without it |
| [OGLE-TR-56 b](#ogle-tr-56-b) | `planets/OGLE-TR-56b.ipynb` | **Not detected in TESS:** 99.3% of the aperture light is from other stars; the transit is below the noise (fitted amplitude 2.4 ± 1.4 × the published depth). All notebook numbers are invalid |
| [WASP-104 b](#wasp-104-b) | `planets/WASP-104b.ipynb` | Shape agrees with K2 (Chen et al. 2021) within 1.3σ in two sectors; no period change (2.2 ± 3.2 ms/yr) |
| [CoRoT-2 b](#corot-2-b) | `planets/CoRoT-2b.ipynb` | ΔBIC 491 for a decreasing period comes from the 79 CoRoT-era times; without them no period change (−3.8 ± 2.5 ms/yr) and TESS falls on the ephemeris within 0.2 min |
| [WASP-11 b](#wasp-11-b) | `planets/WASP-11b.ipynb` | No period change (6.6 ± 5.8 ms/yr); TESS Rp/Rs 3.8% smaller than Bakos et al. (2009), 3.3σ, in two sectors (a close companion, resolved only in Gaia DR4, may bias both values low) |
| [HAT-P-8 b](#hat-p-8-b) | `planets/HAT-P-8b.ipynb` | No period change (−9.9 ± 7.2 ms/yr); Rp/Rs 4–6σ below Latham et al. (2009), and the two sectors differ by 6σ at the same crowding correction |
| [Qatar-1 b](#qatar-1-b) | `planets/Qatar-1b.ipynb` | 295 TESS transits in 20 sectors; shape within 0.9σ of Collins et al. (2017); ΔBIC 27 with published times disappears when their errors are scaled (no period change claimed) |
| [HAT-P-36 b](#hat-p-36-b) | `planets/HAT-P-36b.ipynb` | Shape within 1.9σ of Bakos et al. (2012) in S22 (3.3σ in Rp/Rs in S49); no period change (1.8 ± 2.6 ms/yr) |
| [HAT-P-16 b](#hat-p-16-b) | `planets/HAT-P-16b.ipynb` | Shape within 1.8σ of Buchhave et al. (2010); no period change (−10.2 ± 4.5 ms/yr, ΔBIC 1.3) |
| [WASP-10 b](#wasp-10-b) | `planets/WASP-10b.ipynb` | ΔBIC 51 for a decreasing period, but both TESS sectors sit 4–5 min early by almost the same amount: an offset between eras, not a measured curvature |
| [WASP-41 b](#wasp-41-b) | `planets/WASP-41b.ipynb` | Rp/Rs 2.8σ below Southworth et al. (2016) in S10, 1.8σ in S37; no period change (5.2 ± 2.7 ms/yr) |
| [HAT-P-23 b](#hat-p-23-b) | `planets/HAT-P-23b.ipynb` | No period change over 16 years (0.6 ± 1.4 ms/yr); Rp/Rs 2.3–3.3σ below Bakos et al. (2011) |
| [WASP-48 b](#wasp-48-b) | `planets/WASP-48b.ipynb` | 156 TESS transits; no period change (5.6 ± 4.2 ms/yr); Rp/Rs 2.1–2.2σ below Ciceri et al. (2015) |
| [TrES-3 b](#tres-3-b) | `planets/TrES-3b.ipynb` | Grazing transit (b = 0.88); no period change (0.6 ± 0.9 ms/yr without outliers); one published time is ~14 h off (+1434σ) |
| [TrES-2 b](#tres-2-b) | `planets/TrES-2b.ipynb` | Shape within 1.5σ of Holman et al. (2007) in S26; Gaia DR4 resolves the known 1.2″ companion; no period change (−3.6 ± 1.5 ms/yr) |
| [HAT-P-5 b](#hat-p-5-b) | `planets/HAT-P-5b.ipynb` | Shape within 1.1σ of Bakos et al. (2007); no period change (4.1 ± 4.4 ms/yr) |

**Catalogue v1.0 (2026-12-23):** all 40 pool planets re-run with one frozen pipeline (git tag `v1.0`); every TESS transit time in one table, one row per planet with shape, ephemeris, timing fits and checks: [`catalogue/`](catalogue/README.md). The re-run reproduced every stored result to the last digit except where the v1.0 loader fix added published BJD_TT / "BJD TDB" times (WASP-4 b, WASP-5 b, XO-3 b; see their sections).

**Setup:** Python 3.12, `python -m venv .venv`, then `.venv\Scripts\pip install -r requirements.txt`.

---

## WASP-18 b

I measured the orbit and size of the hot Jupiter WASP-18 b from TESS Sectors 2 and 3 (2-min cadence) and compared my results with published analyses. The aim was to build and check a full analysis pipeline on a known planet before applying it to harder targets.

![Transit fit](figures/transit_fit.png)

### Method
1. Downloaded the SPOC light curve from MAST with `lightkurve`.
2. Removed slow trends with a Savitzky–Golay filter, masking the transits so the filter would not distort them.
3. Found the period with a Box Least Squares periodogram.
4. Measured the time of each of 27 complete transits and fitted a straight line to get the period (O − C diagram below).
5. Wrote my own transit model with quadratic limb darkening (fixed to Claret 2017 values) and a free baseline.
6. Estimated uncertainties with MCMC (`emcee`, 24 walkers × 1,500 steps).

### Results

| Parameter | This work (Sectors 2+3) | Deline et al. (2025) | Shporer et al. (2019) |
|---|---|---|---|
| Period P [d] | 0.9414599 ± 0.0000032 | — | 0.9414526 ± 0.0000016 |
| Rp/Rs | 0.09752 ± 0.00014 | 0.09757 ± 0.00013 | 0.09716 ± 0.00014 |
| a/Rs | 3.483 ± 0.022 | 3.493 ± 0.011 | 3.562 ± 0.022 |
| Impact parameter b | 0.359 ± 0.017 | 0.3605 ± 0.009 | 0.318 ± 0.019 |

My results agree within 0.5σ with Deline et al. (2025), the most complete analysis to date (5 TESS sectors, CHEOPS, free limb darkening). With one sector, a/Rs and b differed from Shporer et al. (2019) by about 3σ; adding Sector 3 reduced this to 2.5σ. Deline et al. report a similar offset from Shporer et al., so the earlier tension is not specific to my method.

![O − C](figures/o_minus_c.png)
![Corner plot](figures/corner.png)

### What I learned from the errors
- **Detrending can distort transits.** Without a transit mask, four transits near data gaps came out too shallow.
- **The baseline matters.** Fixing the out-of-transit flux at exactly 1 made the planet 1.7% too large. A free baseline (−332 ppm) brought Rp/Rs in line with the literature.
- **A search method is not a measurement method.** The BLS period was limited by its grid; individual transit times gave a period good to 0.3 s.

### Limitations and next steps
- Sectors 2 and 3 only; my uncertainties are probably slightly underestimated (fixed limb darkening, no correlated-noise model).
- Next: done for WASP-19 b (below); the pipeline is then applied to a series of hot Jupiters searched for orbital decay, starting with WASP-12 b.

---

## WASP-19 b

WASP-19 b orbits its star in 18.9 hours, one of the shortest periods known for a hot Jupiter, which makes it a classic target in the search for **orbital decay**: if tides shrink the orbit, transits arrive a little earlier each year. I fitted the transit shape in TESS Sector 36 and then timed every complete transit in all seven 2-min TESS sectors from 2019 to 2026.

![Transit fit](figures/wasp-19/s7_transit_fit.png)

### Method
The pipeline in `03_WASP19b_pipeline.ipynb` is written so that only a Config cell changes between targets. What is new compared with WASP-18 b:
- **Transit mask chosen by test, not by guess.** The detrending was repeated with masks of 0–0.2 d; the transit depth is stable once the mask is wider than the transit, and the final mask is 1.5 × the expected duration (2.5 h).
- **Data selection is explicit.** Points are kept only for finite flux and positive uncertainties within ±0.15 d of mid-transit; outliers are reported, none removed.
- **Longer, checked MCMC.** 32 walkers × 4,000 steps; the chain is 79 autocorrelation times long (target > 50).
- **Multi-sector timing.** Each complete transit in Sectors 9, 36, 62, 63, 89, 90 and 99 is timed with the Sector 36 shape; a constant period is compared with a changing one by ΔBIC.

### Results

| Parameter | This work (Sector 36) | Wong et al. (2020, Sector 9) | Difference |
|---|---|---|---|
| Period P [d] | 0.788843 ± 0.000011 | 0.788846 ± 0.000011 | 0.2σ |
| Rp/Rs | 0.14409 ± 0.00075 | 0.15244 ± 0.00087 | **7.3σ** |
| a/Rs | 3.540 ± 0.056 | 3.606 ± 0.060 | 0.8σ |
| Impact parameter b | 0.653 ± 0.016 | 0.638 ± 0.017 | 0.7σ |
| Inclination i [°] | 79.37 ± 0.43 | 79.80 ± 0.44 | 0.7σ |

**No orbital decay in TESS alone.** 205 transits over 6.9 years give P = 0.78883892 ± 0.00000003 d, with timing scatter close to the error bars (reduced χ² = 1.11). The fitted period change is dP/dt = −2.4 ± 2.8 ms/yr, consistent with zero, and a changing period is not preferred (ΔBIC = −4.6). Decay faster than about 8 ms/yr (2σ) is excluded; for comparison, WASP-12 b's orbit shrinks by about 30 ms/yr. (Run with `planets/WASP-19b.ipynb`. Notebook 03 gave 198 transits and 0.4 ± 2.9 ms/yr: it missed 7 transits in Sector 62, because of the ephemeris bug described under Group A.)

**With published times (2008–2018) a period change appears, but it is not a clean decay signal.** Adding 87 published times (Ivshina & Winn 2022) gives dP/dt = −3.8 ± 0.3 ms/yr, ΔBIC = 170, but the quadratic fits poorly (reduced χ² = 2.48), and `checks/timing_sensitivity.py` shows:
- the published times alone show no curvature (−0.6 ± 1.3 ms/yr), and neither does TESS alone (−2.4 ± 2.8);
- the signal comes from joining the two eras;
- with errors inflated by √χ² it stays (ΔBIC 65); without the 4 points > 5σ it drops to −2.8 ± 0.4.

Grading:

- **Established:** a constant period does not fit all times within their quoted errors.
- **Likely:** this is not steady orbital decay, since neither era shows curvature on its own.
- **Hypothesis:** a timing offset between the ground-based and TESS times, or underestimated published errors, or a non-quadratic variation. I have not yet compared this with a published dP/dt for WASP-19 b.

![O − C 2019–2026](figures/wasp-19/s8_multisector_oc.png)

### The Rp/Rs disagreement
All orbital geometry agrees with Wong et al. (2020) within 1σ, but the radius ratio does not. I checked it step by step on Sector 9, the sector they analysed:

| Sector 9 | Rp/Rs | Mid-transit depth [ppm] |
|---|---|---|
| This work, PDCSAP flux | 0.14670 ± 0.00066 | 22,891 |
| This work, SAP flux + their 10.73% dilution correction | 0.14747 ± 0.00067 | 23,128 |
| This work, + their detrending (0.5 d trim, polynomial per segment) | 0.14799 ± 0.00077 | 23,163 |
| Wong et al. (2020) | 0.15244 ± 0.00087 | 23,240, defined as (Rp/Rs)² |

- **Established:** the literature value is quoted correctly (their Table 1, Fit B), and copying their data choices reproduces their transit *depth* to 0.3%. The data agree.
- **Likely:** the gap lies in converting depth to Rp/Rs. At b ≈ 0.65 the planet covers a part of the star brighter than average (limb darkening), so the depth is ≈ 7.5% larger than (Rp/Rs)². Their Rp/Rs behaves as if this factor were left out. The same transit model reproduced Deline et al. (2025) for WASP-18 b, so a bug in my model is unlikely, but I have not confirmed this with an independent code.
- **Hypothesis:** Sectors 9 and 36 differ by 2.6σ in Rp/Rs (0.1467 vs 0.1441). This could be star spots changing the depth, as Wong et al. suggest, but it is not established here.

The default remains the SPOC PDCSAP flux: the method choice moves Rp/Rs by only 0.0013, and PDCSAP gives cleaner transit times. The checks are in `03b_…`, `03c_…` and `03d_…` notebooks.

### Limitations and next steps
- Limb darkening is fixed (Claret 2018) and there is no correlated-noise model, so uncertainties are probably somewhat underestimated.
- Done since: the pipeline is now the module `tess_pipeline.py`, and the decay test was validated on WASP-12 b (below).

---

## Group A: decay candidates run through the module

From here on every planet runs through `tess_pipeline.py`; a notebook in `planets/` only sets the Config (target, sector, limb darkening, literature values, published transit times). Stage 8 times every complete transit in all 2-min TESS sectors and, separately, adds published pre-TESS transit times from the Ivshina & Winn (2022) database (their own TESS times are dropped so nothing is counted twice). A changing period is claimed only if ΔBIC > 10.

| Planet | P [d] | Shape sector | Shape vs literature | TESS times (span) | dP/dt TESS only [ms/yr] | + published times (span) | dP/dt all [ms/yr] | ΔBIC |
|---|---|---|---|---|---|---|---|---|
| WASP-12 b | 1.09 | 20 | all ≤ 0.4σ (Wong et al. 2022) | 119 (3.9 yr) | −24.0 ± 13.1 | 226 (15.8 yr) | **−31.2 ± 0.8** | **1433** |
| WASP-4 b | 1.34 | 2 | all ≤ 0.7σ (Turner et al. 2022) | 120 (8.0 yr) | −0.3 ± 3.9 | 195 (18.9 yr) | −4.8 ± 0.3 | 260 |
| WASP-43 b | 0.81 | 9 | a/Rs, b, i 2.8–2.9σ (Davoudi et al. 2021) | 136 (7.0 yr) | −0.8 ± 1.6 | 253 (15.2 yr) | −0.4 ± 0.2 | −2.3 |
| HAT-P-12 b | 3.21 | 23 | all ≤ 1.3σ (Hartman et al. 2009) | 22 (4.1 yr) | +43 ± 81 | 69 (13.9 yr) | −1.1 ± 3.5 | −4.1 |

**Robustness** (`checks/timing_sensitivity.py`; the results above keep every point):

| Planet | All times | Errors × √χ²r | Without points > 5σ | Published times only |
|---|---|---|---|---|
| WASP-12 b | −31.2 ± 0.8 | −31.2 ± 0.9 (ΔBIC 1204) | −31.2 ± 0.8 (none) | −31.4 ± 2.6 |
| WASP-19 b | −3.8 ± 0.3 | −3.8 ± 0.4 (ΔBIC 65) | −2.8 ± 0.4 (4 removed) | −0.6 ± 1.3 |
| WASP-4 b | −4.8 ± 0.3 | −4.8 ± 0.4 (ΔBIC 146) | −4.8 ± 0.3 (none) | −8.2 ± 1.0 |
| WASP-43 b | −0.4 ± 0.2 | −0.4 ± 0.5 (ΔBIC −4.8) | −0.8 ± 0.2 (10 removed) | +3.1 ± 0.8 |
| HAT-P-12 b | −1.1 ± 3.5 | −1.1 ± 7.3 (ΔBIC −4.2) | +1.2 ± 3.7 (4 removed) | −7.7 ± 11.3 |

Only WASP-12 b gives the same answer in every variant. That is what a real, steady decay should look like.

### WASP-12 b — validation
The one hot Jupiter with well-established orbital decay (Wong et al. 2022: −29.81 ± 0.94 ms/yr). TESS alone (3.9 yr) gives a consistent but non-significant value; with the published times since 2008 the pipeline finds −31.2 ± 0.8 ms/yr (1.1σ from Wong et al.). The decay test is validated. On this planet a wide fit window (±2.5 × T14) left a 6.6σ curvature in the residuals, probably from the planet's phase curve; the default window is now ±1.5 × T14 (`checks/wasp12_window_test.py`).

### WASP-4 b — a period change, cause disputed
The combined data show a decreasing period (ΔBIC = 260), but a quadratic ephemeris does not fit well (reduced χ² = 1.75, with no single outlier), and TESS alone over 8 years shows no curvature (−0.3 ± 3.9 ms/yr, 1.8σ from Turner et al.'s −7.33 ± 0.71). Published work is split between orbital decay (Turner et al. 2022; Baştürk et al. 2025) and a light-travel-time effect from a distant companion seen in radial velocities (Winn & Stefánsson 2025). Transit times alone cannot separate these; I report the period change, not its cause.

### WASP-43 b — the null test
An early claim of orbital decay was later ruled out (Garai et al. 2021: −0.6 ± 1.2 ms/yr). The pipeline agrees: no significant period change with TESS alone or with the published times. The transit shape (Sector 9) differs from Davoudi et al. (2021) by 2.9σ in a/Rs and i, but agrees with Garai et al. (2021: a/Rs = 4.733, i = 81.68°); the two published analyses disagree with each other at that level. Ten published times lie more than 5σ from the ephemeris (reported in the notebook, kept), and the combined fit has reduced χ² ≈ 4: several published timing errors (1–2 s) are probably too small.

### HAT-P-12 b — a longer period (3.2 d)
Only 2–6 complete transits per sector, so the transit shape is less precise; all parameters agree with Hartman et al. (2009) within 1.3σ. The default BLS search range (0.5–3 d) had to be widened. No period change is detected. Parthasarathy et al. (2025) also consider decay unlikely for this planet.

### A pipeline bug found on the way
On WASP-43 b, Stage 8 first timed 0 transits in Sectors 62, 89 and 100. The ephemeris from one sector, extrapolated over ~1,800 orbits, predicted them ~15 min late, outside the ±14 min timing scan, and those transits were skipped. Stage 8 now refits the ephemeris after each sector and prints how far each sector lies from its prediction; all planets were re-run.

On TrES-1 b the same failure came from the main sector itself: Sector 14 has only 5 transits (P error 6.8 × 10⁻⁵ d), and its ephemeris missed Sector 40 by ~25 min, so every later sector gave 0 transits. The scan half-width is now 5σ of the predicted mid-time (from the ephemeris covariance), never less than the old ±0.01 d; a wide scan first uses a coarse grid and then the usual fine one around the minimum. The scan width per sector is printed.

---

## Group B: further decay candidates

Same pipeline. Limb darkening is now computed for every Group B star the same way: Claret (2017) TESS table (ATLAS, quadratic, least squares, ξ = 2 km/s), interpolated in Teff, log g and [Fe/H] by `ld_claret.py` (grid downloaded once to `data/ld/`). Check: for WASP-18 it gives (0.227, 0.311) vs (0.219, 0.313) quoted by Shporer et al. (2019).

| Planet | P [d] | Shape sector | Shape vs literature | TESS times (span) | dP/dt TESS only [ms/yr] | + published times (span) | dP/dt all [ms/yr] | ΔBIC |
|---|---|---|---|---|---|---|---|---|
| TrES-1 b | 3.03 | 14 | all ≤ 1.5σ (Torres et al. 2008) | 54 (5.0 yr) | −10 ± 28 | 95 (21.0 yr) | −12.9 ± 1.9 | 39.7 |

### TrES-1 b
Published rates disagree: −18.4 ± 3.7 ms/yr (Ivshina & Winn 2022), −16.4 ± 4.9 (Doomed Worlds, 2024), −7.1 ± 1.5 (Hagey et al. 2025, who prefer apsidal precession). The transit shape from Sector 14 agrees with Torres et al. (2008) within 1.5σ. TESS alone (54 transits, 8 sectors) shows no curvature (−10 ± 28 ms/yr). With the 41 published times the period decreases at −12.9 ± 1.9 ms/yr (ΔBIC 39.7), between the published values, but the fit is poor (reduced χ² 4.2):

- errors × √χ²r (2.05): −12.9 ± 4.0 ms/yr, ΔBIC 6.0, below the threshold of 10;
- without the 4 points > 5σ: −10.8 ± 2.0 ms/yr, ΔBIC 25;
- published times only: −65 ± 6 ms/yr (reduced χ² 6.5), far from every other value: the pre-TESS times alone are not described by a steady quadratic.

**Likely:** the period of TrES-1 b is decreasing by roughly 10–13 ms/yr. **Not established:** the evidence drops below ΔBIC 10 once the errors are scaled to the scatter, and the published times alone disagree strongly. Timing cannot separate decay from precession here.

| Planet | All times | Errors × √χ²r | Without points > 5σ | Published times only |
|---|---|---|---|---|
| TrES-1 b | −12.9 ± 1.9 | −12.9 ± 4.0 (ΔBIC 6.0) | −10.8 ± 2.0 (4 removed) | −65.0 ± 6.1 |

## Sample drawn by rule

From here on the planets are not chosen by me. `selection/CRITERIA.md` (written and committed before the draw) defines a pool of 40 planets by data quality only, and `selection/build_sample.py` draws 23 of them at random within period × host-Teff cells (seed 42). On 2026-12-20 the sample was extended to the **whole pool**: the 11 planets left (draws 24–34) are analysed in the order given by the same rule and random stream, so the catalogue covers every planet that meets the criteria. They are analysed in draw order, three at a time, with the same pipeline and the same limb-darkening method as Group B. Shape sector = the first SPOC 120-s sector.

| Draw | Planet | P [d] | Host Teff [K] | Shape sector | Shape vs literature | TESS times (span) | dP/dt TESS only [ms/yr] | + published times (span) | dP/dt all [ms/yr] | ΔBIC |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | HAT-P-20 b | 2.88 | 4595 | 44 | Rp/Rs +6.3σ; others ≤ 0.8σ (Bakos et al. 2011) | 34 (2.1 yr) | −1040 ± 540 | 67 (14.7 yr) | 9.6 ± 3.6 | 3.0 |
| 2 | WASP-36 b | 1.54 | 5959 | 8 | Rp/Rs −5.5σ; others 2.0–2.6σ (Smith et al. 2012) | 62 (7.0 yr) | −10 ± 14 | 112 (15.1 yr) | 1.2 ± 1.7 | −4.2 |
| 3 | WASP-3 b | 1.85 | 6400 | 26 | Rp/Rs 0.9σ; a/Rs, b, i 2.7–3.0σ (Southworth 2011) | 78 (4.2 yr) | −17 ± 20 | 157 (17.5 yr) | −0.8 ± 1.5 | −4.8 |
| 4 | WASP-28 b | 3.41 | 6150 | 42 | Rp/Rs +2.5σ; others ≤ 0.8σ (Anderson et al. 2015) | 16 (3.8 yr) | 164 ± 172 | 41 (15.6 yr) | −12 ± 13 | −2.9 |
| 5 | XO-3 b | 3.19 | 6429 | 19 | Rp/Rs −3.9σ; others ≤ 0.6σ (Winn et al. 2008) | 20 (5.0 yr) | 76 ± 57 | 54 (21.0 yr) | [−26.0 ± 5.2] | [21.0] |
| 6 | WASP-46 b | 1.43 | 5620 | 1 | Rp/Rs −2.6σ; others ≤ 0.3σ (Ciceri et al. 2016) | 138 (8.0 yr) | 14 ± 10 | 192 (16.0 yr) | +15.7 ± 1.3 | 148 |
| 7 | WASP-33 b | 1.22 | 7166 | 18 | Rp/Rs −4.3σ; others ≤ 0.8σ (Kálmán et al. 2022, no gravity darkening) | 51 (5.0 yr) | −0.3 ± 9.6 | 80 (17.7 yr) | −2.2 ± 1.1 | 0.1 |
| 8 | WASP-2 b | 2.15 | 5150 | 54 | Rp/Rs −3.9σ; others ≤ 0.7σ (Southworth et al. 2010) | 12 (2.1 yr) | 170 ± 2470 | 41 (17.9 yr) | 4.1 ± 3.6 | −2.4 |
| 9 | WASP-1 b | 2.52 | 6160 | 57 | all ≤ 1.0σ (Maciejewski et al. 2014) | 16 (2.1 yr) | −80 ± 3980 | 45 (18.1 yr) | 13.5 ± 4.9 | 3.8 |
| 10 | KELT-3 b | 2.70 | 6306 | 21 | all ≤ 1.1σ (Pepper et al. 2013) | 17 (2.1 yr) | 4400 ± 2400 | 38 (9.9 yr) | 16.5 ± 13.5 | −2.1 |
| 11 | CoRoT-5 b | 4.04 | 6100 | 6 | all ≤ 0.8σ, but errors 12–17× larger (Raetz et al. 2019) | 15 (6.1 yr) | 49 ± 370 | 49 (17.2 yr) | 36 ± 23 | −1.3 |
| 12 | XO-4 b | 4.13 | 6390 | 20 | Rp/Rs −2.5σ; others ≤ 0.6σ (Villanueva et al. 2016) | 21 (4.1 yr) | 206 ± 129 | 42 (16.2 yr) | −47 ± 12 | 11.1 |
| 13 | OGLE-TR-113 b | 1.43 | 4790 | 63 | Rp/Rs +4.1σ; others ≤ 1.1σ (Hoyer et al. 2016) | 47 (2.9 yr), **unreliable** | (3250 ± 1580) | 69 (23.9 yr) | (−32 ± 3) | (147) |
| 14 | KELT-16 b | 0.97 | 6236 | 15 | all ≤ 0.5σ (Oberst et al. 2017) | 65 (3.0 yr) | −21 ± 44 | 89 (7.3 yr) | −17.3 ± 7.7 | 0.5 |
| 15 | XO-2N b | 2.62 | 5332 | 20 | Rp/Rs +1.6σ; others ≤ 0.4σ (Crouzet et al. 2012) | 24 (3.1 yr) | 302 ± 177 | 51 (18.1 yr) | 7.6 ± 5.5 | −2.0 |
| 16 | WASP-5 b | 1.63 | 5700 | 2 | all ≤ 1.7σ (Southworth et al. 2009) | 87 (7.9 yr) | 14.8 ± 8.9 | 123 (20.0 yr) | 0.3 ± 1.1 | −4.7 |
| 17 | XO-5 b | 4.19 | 5510 | 47 | Rp/Rs −2.4σ; others ≤ 1.7σ (Burke et al. 2008) | 8 (1.0 yr) | −4800 ± 27500 | 34 (19.1 yr) | 21 ± 15 | −1.5 |
| 18 | XO-1 b | 3.94 | 5750 | 24 | Rp/Rs −4.3σ; others ≤ 0.9σ (Torres et al. 2008) | 8 (2.1 yr) | −410 ± 5150 | 102 (18.0 yr) | −9.8 ± 3.0 | 6.3 |
| 19 | TrES-5 b | 1.48 | 5171 | 41 | all ≤ 1.3σ (Maciejewski et al. 2016) | 123 (3.3 yr) | −232 ± 72 | 179 (14.9 yr) | −8.1 ± 1.8 | 14.3 |
| 20 | OGLE-TR-56 b | 1.21 | 6050 | 39 | **not detected** (see [OGLE-TR-56 b](#ogle-tr-56-b)) | — | — | 27 published only | — | — |
| 21 | WASP-104 b | 1.76 | 5475 | 45 | all ≤ 1.3σ (Chen et al. 2021) | 26 (0.1 yr) | (one season) | 107 (8.8 yr) | 2.2 ± 3.2 | −4.2 |
| 22 | CoRoT-2 b | 1.74 | 5625 | 54 | Rp/Rs −2.5σ, b −2.2σ, i +2.3σ; a/Rs 1.1σ (Alonso et al. 2008) | 18 (2.1 yr) | −1240 ± 1660 | 135 (19.1 yr) | −36.0 ± 1.6 | 491 |
| 23 | WASP-11 b | 3.72 | 4800 | 42 | Rp/Rs −3.3σ; others ≤ 1.0σ (Bakos et al. 2009) | 15 (3.2 yr) | −317 ± 134 | 35 (16.9 yr) | 6.6 ± 5.8 | −2.3 |
| 24 | HAT-P-8 b | 3.08 | 6200 | 56 | Rp/Rs −3.9σ; others ≤ 1.4σ (Latham et al. 2009) | 14 (2.1 yr) | −3600 ± 3300 | 54 (16.8 yr) | −9.9 ± 7.2 | −2.1 |
| 25 | Qatar-1 b | 1.42 | 5013 | 17 | all ≤ 0.9σ (Collins et al. 2017) | 295 (5.2 yr) | 5.0 ± 7.6 | 378 (13.7 yr) | 5.4 ± 0.9 | 27.0 |
| 26 | HAT-P-36 b | 1.33 | 5620 | 22 | all ≤ 1.9σ (Bakos et al. 2012) | 42 (4.1 yr) | −14 ± 25 | 77 (13.2 yr) | 1.8 ± 2.6 | −3.9 |
| 27 | HAT-P-16 b | 2.78 | 6140 | 17 | all ≤ 1.8σ (Buchhave et al. 2010) | 23 (5.0 yr) | −33 ± 39 | 51 (15.3 yr) | −10.2 ± 4.5 | 1.3 |
| 28 | WASP-10 b | 3.09 | 4675 | 56 | all ≤ 1.7σ (Johnson et al. 2009) | 15 (2.1 yr) | −1940 ± 2850 | 56 (17.1 yr) | −22.2 ± 3.0 | 50.9 |
| 29 | WASP-41 b | 3.05 | 5545 | 10 | Rp/Rs −2.8σ; others ≤ 0.9σ (Southworth et al. 2016) | 25 (7.0 yr) | 19 ± 15 | 46 (19.0 yr) | 5.2 ± 2.7 | −0.1 |
| 30 | HAT-P-23 b | 1.21 | 5905 | 54 | Rp/Rs −3.3σ; others ≤ 1.8σ (Bakos et al. 2011) | 57 (2.1 yr) | −610 ± 790 | 95 (16.2 yr) | 0.6 ± 1.4 | −4.4 |
| 31 | WASP-48 b | 2.14 | 5920 | 23 | Rp/Rs −2.1σ; others ≤ 1.2σ (Ciceri et al. 2015) | 156 (4.5 yr) | 28 ± 40 | 186 (14.3 yr) | 5.6 ± 4.2 | −3.5 |
| 32 | TrES-3 b | 1.31 | 5650 | 25 | a/Rs −2.3σ; others ≤ 1.7σ, Rp/Rs ± 0.011 (grazing) (Sozzetti et al. 2009) | 129 (4.2 yr) | 3.7 ± 13.8 | 301 (17.3 yr) | (−0.2 ± 0.4) | (−5.3) |
| 33 | TrES-2 b | 2.47 | 5850 | 26 | all ≤ 1.5σ (Holman et al. 2007) | 92 (4.2 yr) | −16 ± 39 | 191 (18.1 yr) | −3.6 ± 1.5 | 0.2 |
| 34 | HAT-P-5 b | 2.79 | 5960 | 26 | all ≤ 1.1σ (Bakos et al. 2007) | 54 (4.1 yr) | 8 ± 74 | 77 (17.1 yr) | 4.1 ± 4.4 | −3.5 |

OGLE-TR-113 b: the per-transit TESS times and the fits built on them are shown in brackets because they are not valid (see [OGLE-TR-113 b](#ogle-tr-113-b)). OGLE-TR-56 b: no TESS result is valid; the planet is left out of the other tables. CoRoT-2 b: the dP/dt and ΔBIC of the full set are driven by the CoRoT-era times; see [CoRoT-2 b](#corot-2-b). Draw 23 was the last of the original draw; draws 24–34 complete the pool. XO-3 b: the full-set fit is in brackets because one Spitzer time (18σ) drives it; without it 4.5 ± 5.6 ms/yr (see [XO-3 b](#xo-3-b)). TrES-3 b: the full-set fit is in brackets because one published time ~14 h off (+1434σ) gives χ²r 6900; without the points > 5σ the result is 0.6 ± 0.9 ms/yr (see [TrES-3 b](#tres-3-b)). Qatar-1 b: the ΔBIC 27 does not survive error scaling (ΔBIC −1.2); see [Qatar-1 b](#qatar-1-b).

Timing sensitivity (`checks/timing_sensitivity.py`), dP/dt in ms/yr:

| Planet | All times | Errors × √χ²r | Without points > 5σ | Published times only |
|---|---|---|---|---|
| HAT-P-20 b | 9.6 ± 3.6 (χ²r 4.2) | 9.6 ± 7.3 (ΔBIC −2.5) | 11.7 ± 3.6 (1 removed, ΔBIC 6.5) | −51 ± 27 |
| WASP-36 b | 1.2 ± 1.7 | 1.2 ± 2.0 | 1.2 ± 1.7 (none removed) | 24 ± 17 |
| WASP-3 b | −0.8 ± 1.5 | −0.8 ± 2.2 | −0.5 ± 1.5 (1 removed) | 8 ± 9 |
| WASP-28 b | −12 ± 13 (χ²r 2.3) | −12 ± 20 | −12 ± 13 (none removed) | −57 ± 93 |
| XO-3 b | −26.0 ± 5.2 (χ²r 6.4) | −26.0 ± 13.1 (ΔBIC −0.1) | 4.5 ± 5.6 (1 removed, ΔBIC −3.3) | 172 ± 54 (χ²r 2.2) |
| WASP-46 b | +15.7 ± 1.3 (χ²r 14.9, ΔBIC 148) | +15.7 ± 4.9 (ΔBIC 5.1) | +9.0 ± 1.6 (23 removed, ΔBIC 25) | +175 ± 8 (χ²r 42.8) |
| WASP-33 b | −2.2 ± 1.1 (χ²r 6.6) | −2.2 ± 2.7 (ΔBIC −3.7) | −2.3 ± 1.1 (2 removed) | −0.7 ± 3.3 (χ²r 8.4) |
| WASP-2 b | 4.1 ± 3.6 (χ²r 2.0) | 4.1 ± 5.0 | 4.1 ± 3.6 (none removed) | −10 ± 19 |
| WASP-1 b | 13.5 ± 4.9 (χ²r 1.6, ΔBIC 3.8) | 13.5 ± 6.2 (ΔBIC 1.0) | 13.5 ± 4.9 (none removed) | 26 ± 31 |
| KELT-3 b | 16.4 ± 13.5 (χ²r 2.3) | 16.4 ± 20.2 | 16.4 ± 13.5 (none removed) | 306 ± 142 |
| CoRoT-5 b | 36.5 ± 22.7 (χ²r 0.8) | 36.5 ± 20.2 (errors × 0.89) | 36.5 ± 22.7 (none removed) | −69 ± 253 |
| XO-4 b | −47.1 ± 12.2 (χ²r 3.6, ΔBIC 11.1) | −47.1 ± 23.3 (ΔBIC 0.4) | −41.5 ± 12.2 (1 removed, ΔBIC 7.7) | 251 ± 307 (χ²r 5.8) |
| OGLE-TR-113 b | (−31.9 ± 2.6, χ²r 26, ΔBIC 147) | (−31.9 ± 13.3, ΔBIC 1.6) | (−9.7 ± 2.7, 5 removed) | −2.4 ± 5.0 (χ²r 2.2, ΔBIC −2.9) |
| KELT-16 b | −17.3 ± 7.7 (χ²r 1.0) | −17.3 ± 7.7 | −17.3 ± 7.7 (none removed) | −17 ± 46 |
| XO-2N b | 7.6 ± 5.5 (χ²r 3.0) | 7.6 ± 9.6 | 7.6 ± 5.5 (none removed) | −44 ± 10 (χ²r 1.8, ΔBIC 16.0) |
| WASP-5 b | 0.3 ± 1.1 (χ²r 1.5) | 0.3 ± 1.4 | 0.3 ± 1.1 (none removed) | −5.9 ± 12.1 (χ²r 2.4) |
| XO-5 b | 21 ± 15 (χ²r 1.1) | 21 ± 15 | 21 ± 15 (none removed) | −324 ± 152 |
| XO-1 b | −9.8 ± 3.0 (χ²r 3.2, ΔBIC 6.3) | −9.8 ± 5.3 (ΔBIC −1.2) | −9.6 ± 3.0 (1 removed, ΔBIC 5.9) | 18 ± 11 (χ²r 3.4) |
| TrES-5 b | −8.1 ± 1.8 (χ²r 44.5, ΔBIC 14.3) | −8.1 ± 12.2 (ΔBIC −4.7) | −7.0 ± 1.8 (2 removed, χ²r 1.3, ΔBIC 9.5) | −15.0 ± 3.6 (χ²r 146) |
| WASP-104 b | 2.2 ± 3.2 (χ²r 1.4) | 2.2 ± 3.9 | 2.2 ± 3.2 (none removed) | −2.0 ± 4.2 (χ²r 1.7) |
| CoRoT-2 b | −36.0 ± 1.6 (χ²r 54.8, ΔBIC 491) | −36.0 ± 12.0 (ΔBIC 4.1) | −33.1 ± 1.9 (59 removed, χ²r 6.3, ΔBIC 307) | −155 ± 6 (χ²r 59.3) |
| WASP-11 b | 6.6 ± 5.8 (χ²r 2.6) | 6.6 ± 9.4 | 0.1 ± 6.0 (1 removed) | −37 ± 84 (χ²r 4.0) |
| HAT-P-8 b | −9.9 ± 7.2 (χ²r 4.6) | −9.9 ± 15.3 | −14.9 ± 7.2 (1 removed, ΔBIC 0.3) | 85 ± 81 (χ²r 5.5) |
| Qatar-1 b | 5.4 ± 0.9 (χ²r 6.9, ΔBIC 27.0) | 5.4 ± 2.5 (ΔBIC −1.2) | 4.0 ± 1.0 (6 removed, χ²r 1.06, ΔBIC 8.9) | −154 ± 9 (χ²r 24.4) |
| HAT-P-36 b | 1.8 ± 2.6 (χ²r 1.4) | 1.8 ± 3.1 | 1.8 ± 2.6 (none removed) | −8 ± 21 (χ²r 2.0) |
| HAT-P-16 b | −10.2 ± 4.5 (χ²r 3.0, ΔBIC 1.3) | −10.2 ± 7.8 (ΔBIC −2.2) | −10.2 ± 4.5 (none removed) | −328 ± 83 (χ²r 4.1, ΔBIC 12.4) |
| WASP-10 b | −22.2 ± 3.0 (χ²r 2.7, ΔBIC 50.9) | −22.2 ± 4.9 (ΔBIC 16.3) | −22.2 ± 3.0 (none removed) | −33 ± 18 (χ²r 2.9, ΔBIC −0.4) |
| WASP-41 b | 5.2 ± 2.7 (χ²r 3.9) | 5.2 ± 5.3 | 2.6 ± 2.7 (2 removed) | −86 ± 25 (χ²r 7.3, ΔBIC 8.2) |
| HAT-P-23 b | 0.6 ± 1.4 (χ²r 1.3) | 0.6 ± 1.6 | 0.6 ± 1.4 (none removed) | 4.7 ± 4.5 (χ²r 0.7) |
| WASP-48 b | 5.6 ± 4.2 (χ²r 3.0) | 5.6 ± 7.4 | 5.8 ± 4.3 (5 removed, χ²r 1.5) | −148 ± 64 (χ²r 14.5) |
| TrES-3 b | (−0.2 ± 0.4, χ²r 6913) | (−0.2 ± 32.8, errors × 83) | 0.6 ± 0.9 (22 removed, χ²r 1.7) | (244 ± 2, χ²r 12017) |
| TrES-2 b | −3.6 ± 1.5 (χ²r 2.8) | −3.6 ± 2.6 | −2.6 ± 1.6 (1 removed) | −6.6 ± 4.6 (χ²r 4.4) |
| HAT-P-5 b | 4.1 ± 4.4 (χ²r 1.7) | 4.1 ± 5.7 | −1.2 ± 4.5 (1 removed) | −50 ± 30 (χ²r 3.7) |

Transit shape in a second, independent sector (`checks/shape_second_sector.py`), to separate a sector problem from a real disagreement:

| Planet | Sector | Rp/Rs | a/Rs | b | Literature Rp/Rs |
|---|---|---|---|---|---|
| HAT-P-20 b | 44 | 0.1398 ± 0.0009 | 11.29 ± 0.21 | 0.602 ± 0.020 | 0.1284 ± 0.0016 |
| HAT-P-20 b | 71 | 0.1428 ± 0.0007 | 10.82 ± 0.16 | 0.658 ± 0.013 | |
| WASP-36 b | 8 | 0.1309 ± 0.0012 | 5.50 ± 0.17 | 0.714 ± 0.021 | 0.13842 ± 0.00072 |
| WASP-36 b | 61 | 0.1309 ± 0.0012 | 6.08 ± 0.23 | 0.637 ± 0.036 | |
| WASP-28 b | 42 | 0.1184 ± 0.0013 | 8.53 ± 0.45 | 0.35 ± 0.15 | 0.1140 ± 0.0012 |
| WASP-28 b | 70 | 0.1141 ± 0.0006 | 8.90 ± 0.10 | 0.10 ± 0.09 | |
| XO-3 b | 19 | 0.0878 ± 0.0004 | 7.04 ± 0.15 | 0.689 ± 0.017 | 0.0906 ± 0.0006 |
| XO-3 b | 59 | 0.0865 ± 0.0004 | 7.13 ± 0.15 | 0.674 ± 0.017 | |
| WASP-46 b | 1 | 0.1368 ± 0.0015 | 5.82 ± 0.19 | 0.724 ± 0.023 | 0.14075 ± 0.00035 |
| WASP-46 b | 27 | 0.1405 ± 0.0015 | 5.83 ± 0.18 | 0.724 ± 0.021 | |
| WASP-33 b | 18 | 0.1088 ± 0.0003 | 3.62 ± 0.02 | 0.08 ± 0.06 | 0.1121 ± 0.0007 |
| WASP-33 b | 58 | 0.1092 ± 0.0003 | 3.66 ± 0.03 | 0.10 ± 0.08 | |
| WASP-2 b | 54 | 0.1280 ± 0.0010 | 8.20 ± 0.19 | 0.713 ± 0.017 | 0.1328 ± 0.0007 |
| WASP-2 b | 81 | 0.1295 ± 0.0010 | 7.86 ± 0.17 | 0.733 ± 0.014 | |
| WASP-1 b | 57 | 0.1041 ± 0.0005 | 5.66 ± 0.11 | 0.17 ± 0.11 | 0.10362 ± 0.00075 |
| WASP-1 b | 84 | 0.1033 ± 0.0004 | 5.71 ± 0.05 | 0.09 ± 0.07 | |
| KELT-3 b | 21 | 0.0944 ± 0.0004 | 5.77 ± 0.10 | 0.652 ± 0.016 | 0.0939 ± 0.0011 |
| KELT-3 b | 48 | 0.0940 ± 0.0004 | 5.92 ± 0.09 | 0.625 ± 0.016 | |
| CoRoT-5 b | 6 | 0.116 ± 0.014 | 12.0 ± 2.9 | 0.47 ± 0.36 | 0.1155 ± 0.0008 |
| CoRoT-5 b | 33 | 0.115 ± 0.010 | 11.2 ± 3.2 | 0.66 ± 0.28 | |
| XO-4 b | 20 | 0.0856 ± 0.0004 | 7.67 ± 0.13 | 0.15 ± 0.11 | 0.08712 ± 0.00049 |
| XO-4 b | 47 | 0.0868 ± 0.0003 | 7.71 ± 0.11 | 0.13 ± 0.10 | |
| OGLE-TR-113 b | 63 | 0.205 ± 0.015 | 5.9 ± 0.9 | 0.37 ± 0.27 | 0.14436 ± 0.00092 |
| OGLE-TR-113 b | 64 | 0.216 ± 0.014 | 5.9 ± 0.6 | 0.33 ± 0.26 | |
| KELT-16 b | 15 | 0.1077 ± 0.0007 | 3.24 ± 0.10 | 0.28 ± 0.13 | 0.1070 ± 0.0013 |
| KELT-16 b | 41 | 0.1081 ± 0.0006 | 3.31 ± 0.08 | 0.22 ± 0.12 | |
| XO-2N b | 20 | 0.1047 ± 0.0010 | 8.10 ± 0.27 | 0.22 ± 0.14 | 0.10304 ± 0.00037 |
| XO-2N b | 47 | 0.1037 ± 0.0007 | 8.12 ± 0.17 | 0.16 ± 0.12 | |
| WASP-5 b | 2 | 0.1083 ± 0.0006 | 5.73 ± 0.13 | 0.18 ± 0.12 | 0.1110 ± 0.0014 |
| WASP-5 b | 29 | 0.1095 ± 0.0007 | 5.72 ± 0.15 | 0.21 ± 0.13 | |
| XO-5 b | 47 | 0.0984 ± 0.0010 | 11.37 ± 0.44 | 0.24 ± 0.16 | 0.106 ± 0.003 |
| XO-5 b | 60 | 0.1000 ± 0.0013 | 11.27 ± 0.48 | 0.25 ± 0.16 | |
| XO-1 b | 24 | 0.1293 ± 0.0006 | 11.24 ± 0.24 | 0.21 ± 0.11 | 0.1326 ± 0.0005 |
| XO-1 b | 51 | 0.1307 ± 0.0008 | 10.97 ± 0.31 | 0.31 ± 0.09 | |
| TrES-5 b | 41 | 0.1387 ± 0.0024 | 5.91 ± 0.33 | 0.63 ± 0.06 | 0.14203 ± 0.00088 |
| TrES-5 b | 55 | 0.1365 ± 0.0030 | 6.38 ± 0.50 | 0.53 ± 0.12 | |
| WASP-104 b | 45 | 0.1216 ± 0.0014 | 6.47 ± 0.23 | 0.724 ± 0.024 | 0.11992 ± 0.00011 |
| WASP-104 b | 46 | 0.1188 ± 0.0021 | 6.49 ± 0.35 | 0.715 ± 0.040 | |
| CoRoT-2 b | 54 | 0.1645 ± 0.0007 | 6.77 ± 0.06 | 0.09 ± 0.07 | 0.1667 ± 0.0006 |
| CoRoT-2 b | 81 | 0.1629 ± 0.0005 | 6.78 ± 0.05 | 0.09 ± 0.07 | |
| WASP-11 b | 42 | 0.1282 ± 0.0007 | 12.19 ± 0.22 | 0.16 ± 0.11 | 0.1332 ± 0.0013 |
| WASP-11 b | 58 | 0.1283 ± 0.0004 | 12.26 ± 0.09 | 0.08 ± 0.07 | |
| HAT-P-8 b | 56 | 0.0916 ± 0.0002 | 6.52 ± 0.05 | 0.09 ± 0.08 | 0.0953 ± 0.0009 |
| HAT-P-8 b | 83 | 0.0898 ± 0.0002 | 6.48 ± 0.03 | 0.07 ± 0.06 | |
| Qatar-1 b | 17 | 0.1452 ± 0.0011 | 6.35 ± 0.15 | 0.631 ± 0.023 | 0.14629 ± 0.00064 |
| Qatar-1 b | 21 | 0.1440 ± 0.0010 | 6.32 ± 0.14 | 0.632 ± 0.022 | |
| HAT-P-36 b | 22 | 0.1210 ± 0.0005 | 5.08 ± 0.07 | 0.13 ± 0.10 | 0.1186 ± 0.0012 |
| HAT-P-36 b | 49 | 0.1228 ± 0.0005 | 5.14 ± 0.06 | 0.11 ± 0.09 | |
| HAT-P-16 b | 17 | 0.1044 ± 0.0005 | 7.63 ± 0.17 | 0.19 ± 0.12 | 0.1071 ± 0.0014 |
| HAT-P-16 b | 57 | 0.1052 ± 0.0003 | 7.76 ± 0.07 | 0.10 ± 0.08 | |
| WASP-10 b | 56 | 0.1569 ± 0.0010 | 11.85 ± 0.26 | 0.27 ± 0.08 | 0.1592 ± 0.0008 |
| WASP-10 b | 83 | 0.1540 ± 0.0010 | 12.01 ± 0.28 | 0.23 ± 0.10 | |
| WASP-41 b | 10 | 0.1344 ± 0.0005 | 9.98 ± 0.12 | 0.13 ± 0.09 | 0.1365 ± 0.0006 |
| WASP-41 b | 37 | 0.1352 ± 0.0004 | 10.05 ± 0.07 | 0.08 ± 0.07 | |
| HAT-P-23 b | 54 | 0.1120 ± 0.0009 | 4.64 ± 0.16 | 0.24 ± 0.14 | 0.1169 ± 0.0012 |
| HAT-P-23 b | 55 | 0.1134 ± 0.0009 | 4.58 ± 0.16 | 0.27 ± 0.14 | |
| WASP-48 b | 23 | 0.0934 ± 0.0009 | 4.58 ± 0.18 | 0.66 ± 0.04 | 0.0958 ± 0.0008 |
| WASP-48 b | 26 | 0.0932 ± 0.0009 | 4.72 ± 0.20 | 0.63 ± 0.04 | |
| TrES-3 b | 25 | 0.174 ± 0.011 | 5.61 ± 0.12 | 0.88 ± 0.02 | 0.1655 ± 0.0020 |
| TrES-3 b | 26 | 0.163 ± 0.003 | 5.95 ± 0.09 | 0.84 ± 0.01 | |
| TrES-2 b | 26 | 0.1257 ± 0.0011 | 7.91 ± 0.14 | 0.842 ± 0.007 | 0.1253 ± 0.0010 |
| TrES-2 b | 40 | 0.1210 ± 0.0010 | 7.97 ± 0.17 | 0.832 ± 0.008 | |
| HAT-P-5 b | 26 | 0.1120 ± 0.0011 | 7.72 ± 0.37 | 0.34 ± 0.15 | 0.1106 ± 0.0006 |
| HAT-P-5 b | 40 | 0.1114 ± 0.0006 | 8.09 ± 0.15 | 0.16 ± 0.11 | |

### HAT-P-20 b
A K3 dwarf with a star 1.1 mag fainter (i band) 6.9″ away, inside one TESS pixel. SPOC's crowding value CROWDSAP = 0.79 matches the TIC: the neighbour (TIC 26826072, Tmag 11.76, 1.47 mag fainter) gives 10^(−1.47/2.5)/(1 + 10^(−1.47/2.5)) = 20.5% of the aperture flux, so PDCSAP removes it once, as it should (a duplicate TIC entry of the neighbour is not counted twice; that would give CROWDSAP ≈ 0.66).

- **Established:** TESS Rp/Rs is 0.140–0.143, larger than Bakos et al. (2011) by 6.3σ (S44) and 8.2σ (S71). a/Rs, b and i agree within 1.2σ in both sectors.
- **Established:** the two sectors differ from each other by 2.6σ in Rp/Rs.
- **Hypotheses, not tested:** (a) the ground-based value is diluted by the neighbour (Bakos et al. fitted a blend factor; their depth is 16–19% shallower than TESS, which unremoved light of 16–19% of the total would explain); (b) unocculted spots on an active K dwarf deepen transits by an amount that changes between sectors; (c) the TESS crowding value depends on TIC magnitudes that are themselves uncertain. Published Rp/Rs values also disagree with each other (0.1284 ± 0.0016, Bakos et al. 2011; 0.155 ± 0.010, Esposito et al. 2017, as listed in the NASA Exoplanet Archive).
- **Timing:** no period change. The combined fit is poor (χ²r 4.2) and ΔBIC is 3.0, falling to −2.5 with errors scaled. One published time (Sun et al. 2017, epoch −1365) is 7σ off and is kept.

### WASP-36 b
- **Established:** TESS Rp/Rs = 0.1309 in both Sector 8 and Sector 61, smaller than Smith et al. (2012) by 5.5σ and than Mancini et al. (2016, 0.13677 ± 0.00056) by 4.5σ. Contamination is negligible (CROWDSAP 0.99).
- **Established:** the a/Rs, b, i differences in Sector 8 (2.0–2.6σ) do not repeat in Sector 61 (≤ 0.7σ): they were noise in a faint star (Tmag 12.2).
- **Hypothesis:** Mancini et al. found Rp/Rs varying with wavelength between 0.128 and 0.144 across their light curves; a lower value in the red TESS band would be consistent with that, but is not tested here.
- **Timing:** no period change (1.2 ± 1.7 ms/yr over 15 years), stable in every sensitivity variant.

### WASP-3 b
- **Established:** Rp/Rs agrees with Southworth (2011) within 0.9σ. a/Rs, b and i differ by 2.7–3.0σ, but these three move together (b = a/Rs · cos i), so it is one disagreement in the transit geometry, not three. The literature itself spans b ≈ 0.41–0.55.
- **Note:** the literature k, b and their errors were converted here from Southworth's r_A, r_b and i, assuming independent errors (approximate).
- **Timing:** no period change (−0.8 ± 1.5 ms/yr over 17.5 years), stable in every variant.

### WASP-28 b
- **Established:** in Sector 70 the shape agrees with Anderson et al. (2015) within 0.8σ in every parameter (Rp/Rs 0.1σ).
- **Likely:** Sector 42 (the shape sector by rule) is affected by systematics: reduced χ² 1.65 in the first fit, a baseline offset of +640 ppm, O − C reduced χ² 7.6 over 5 transits, and its last transit (epoch 6, near the end of the sector) 630 s early (−4.3σ, kept). Its Rp/Rs is 2.9σ above Sector 70. Contamination is negligible (CROWDSAP 0.999). The rule (first sector) is kept; Sector 70 is reported beside it.
- **Note:** with the default 4000 MCMC steps chain/τ was 29 (< 50), because b near 0 is weakly constrained; the chain was lengthened to 12 000 steps (chain/τ 67). The results did not change.
- **Timing:** no period change (−12 ± 13 ms/yr over 15.6 years). 25 published times in plain "BJD" (Močnik et al. 2020) are not used (selection rule).

### XO-3 b
- **Eccentric orbit** (e ≈ 0.28). The transit model is circular; a circular fit measures the sky speed during transit, so it was expected to give a/Rs about 2.4% lower than the true value (g = (1 + e sin ω)/√(1 − e²) = 0.976; Kipping 2010), i.e. 6.90 instead of 7.07. TESS gives 7.04 ± 0.15 and 7.13 ± 0.15: consistent with both, because the literature error (0.31) is larger than the effect. b is not affected.
- **Established:** TESS Rp/Rs = 0.0878 (S19) and 0.0865 (S59), smaller than Winn et al. (2008, z band) by 3.9σ and 5.7σ. Contamination is negligible (CROWDSAP 0.99). The two sectors differ by 2.0σ.
- **Likely:** the published values themselves disagree (0.0906, Winn et al. 2008; 0.0915, Tsantaki et al. 2014; 0.08825 ± 0.00037, Wong et al. 2014, Spitzer 4.5 μm). TESS agrees with Wong et al. within 0.8σ (S19) and 3.0σ (S59).
- **Timing, v1.0:** with all 54 times the quadratic is preferred (−26.0 ± 5.2 ms/yr, ΔBIC 21.0), but the fit is poor (χ²r 6.4) and **one point drives it**: the Spitzer time of orbit 702 (Wong et al. 2014, BJD_TT, ± 0.43 min) lies 7.9 min (18σ) from the line through the other times. The other Spitzer time (orbit 349) is 4σ off. Without the one point > 5σ: 4.5 ± 5.6 ms/yr (ΔBIC −3.3); with errors scaled by √χ²r: ΔBIC −0.1. TESS alone: no curvature. **Established:** one published time decides the result. **Not established:** a period change. The compilation copies Wong et al. correctly (their Table 2: BJD_TT 2455292.4320 and 2456419.0441, ± 0.0003 d each, converted from BJD_UTC to BJD_TT, each transit fitted on its own), so it is not a transcription error. **Hypothesis:** the Spitzer error is too small for this time, or the eccentric orbit (e ≈ 0.28) shifts timing between bands or epochs; not tested. Before v1.0 the two BJD_TT times were not loaded (loader bug, fixed), and the result was 6.5 ± 5.6 ms/yr (ΔBIC −2.6).
- **Literature:** Yang & Wei (2022, PASP 134, 024401) report Ṗ = −6.2 × 10⁻⁹ ± 2.9 × 10⁻¹⁰ (dimensionless, "days per orbit per day" in their text; the abstract says "per orbit"), i.e. P/Ṗ = 1.4 Myr and ≈ −196 ms/yr, from TESS plus archival times. Our value, even with the Spitzer point, is far smaller. Their TESS times were 17.6 min earlier than an older ephemeris; here the published times lie within 19 min of the TESS linear ephemeris. A later study of the near-UV transit (arXiv:2605.05068, read only in summary) also finds no timing variations explained by decay. Not resolved here: which archival times and ephemeris Yang & Wei used.

### WASP-46 b
- **Established:** shape agrees with Ciceri et al. (2016) within 0.3σ in a/Rs, b, i in both sectors; Rp/Rs is 2.6σ low in Sector 1 and 0.1σ in Sector 27 (the sectors differ by 1.8σ). CROWDSAP 0.91: 9% of the aperture flux is removed by SPOC.
- **TESS alone:** 138 times over 8 years, a straight line fits (χ²r 0.99), dP/dt = 14 ± 10 ms/yr.
- **With published times:** ΔBIC = 148 for a quadratic, but the period is *increasing* (+15.7 ± 1.3 ms/yr), and the fit is very poor (χ²r 14.9): 23 of 54 published times are more than 5σ from it, from all three sources in table4 (2016MNRAS.456..990C, 2017MNRAS.471..650M, 2018MNRAS.473.5126P), all in BJD_TDB. The published times alone give +175 ms/yr with χ²r 42.8. Ciceri et al. already found χ²ν = 22.7 for their own times and concluded that the timing errors are underestimated.
- **Not established:** the period change. With errors scaled to the scatter ΔBIC falls to 5.1. An increasing period cannot be tidal decay; the likely cause is underestimated errors or systematics in the ground-based times.
- **New with Gaia DR4 (2026-12):** DR4 fits an acceleration solution to WASP-46 (JerkColour, significance 5.4, flags 0, not blended): sky-plane acceleration 49 ± 9 m/s/yr, mostly in declination (−0.027 ± 0.005 mas/yr²). A line-of-sight acceleration of +38 ± 3 m/s/yr would produce the measured +15.7 ms/yr through the light-travel time (dP/dt = P a_r / c). **Established:** the host accelerates. **Likely:** an unseen companion. **Hypothesis:** the same companion causes the apparent period increase; Gaia does not measure the line-of-sight part or its sign. Test: radial velocities should show a trend of about +38 m/s/yr. See [Gaia DR4](#gaia-dr4-close-companions-and-acceleration-report-only).

### WASP-33 b
WASP-33 is a bright (Tmag 7.9), fast-rotating A star. Five effects matter here, and the pipeline models none of them. All five were stated in the notebook before the fit:
- δ Scuti pulsations, with periods of ~0.7–13 h and amplitudes up to ~0.8 ppt;
- a strongly misaligned orbit (λ ≈ −111°);
- gravity darkening;
- nodal precession: b changes by ≈ −0.025 per year (Watanabe et al. 2022).

Results:
- **Established: the pulsations dominate the residuals.**
  - Reduced χ² of the first fit is 37.5 in S18 and 36.0 in S58, so bin errors were scaled by 6.1 and 6.2.
  - The measured scatter (1330 ppm) is 4× the pipeline errors (334 ppm).
  - The errors below assume the scaled noise is white between 2-min bins, so they are probably still too small.
- **Established:** a/Rs, b and i agree within 0.8σ in both sectors with Kálmán et al. (2022), who fitted the same S18 data without gravity darkening.
- **Rp/Rs depends on the method.**
  - TESS gives 0.1088 (S18) and 0.1092 (S58). These are 4.3σ and 3.8σ below Kálmán et al. without gravity darkening (0.1121 ± 0.0007).
  - They are within 1σ of three other fits: Kálmán et al. with gravity darkening (0.1098 ± 0.0012), Dholakia et al. (2022, 0.1088 ± 0.0003), and the CHEOPS fit without gravity darkening (Smith et al. 2024, 0.10918 ± 0.00098).
  - Published values for the same data spread by more than their errors. The likely cause is how each analysis treats the pulsations (not tested here).
- **Nodal precession:** |b| = 0.08 ± 0.06 in S18 and 0.10 ± 0.08 in S58.
  - Both are consistent with Doppler tomography near S18 (|b| = 0.059 ± 0.007) and with the predicted |b| ≈ 0.13 in late 2022.
  - The photometric errors are too large to see the change.
- **Timing: no period change.**
  - In S18 alone the O − C reduced χ² is 4.8 and the period is 3.7σ from the literature. As a result, the S18-only prediction for S58 was off by 66 min, 3.4σ of its predicted uncertainty. The ±97 min scan still found every transit.
  - All TESS times together give χ²r 5.8: the pulsations shift individual times by more than their formal errors.
  - With published times: −2.2 ± 1.1 ms/yr (ΔBIC 0.1), and −2.2 ± 2.7 with errors scaled.

### WASP-2 b
WASP-2 is a K1 dwarf with a faint star 0.76″ away (Daemgen et al. 2009). That star is **not in the TIC**, so SPOC does not remove its light: CROWDSAP 0.988 covers other stars only. Before the fit, I predicted that this alone would lower Rp/Rs by ~1–1.5%.
- **Established:** TESS Rp/Rs is lower than Southworth et al. (2010, third light included) in both sectors:

  | Sector | TESS Rp/Rs | Below Southworth et al. |
  |---|---|---|
  | S54 | 0.1280 | 3.6% (3.9σ) |
  | S81 | 0.1295 | 2.5% (2.8σ) |

  The two sectors agree with each other within 1.1σ. a/Rs, b and i agree with the literature within 1.1σ.
- **Likely:** the companion explains only part of the difference. To explain all of it, the companion would need 5–7% of the TESS-band light, 3–4× its R-band share (1.76%). Not measured here.
- **Note on the literature:** published Rp/Rs values range from 0.128 to 0.134.
  - 0.128 is Addison et al. (2019), as listed in the NASA Exoplanet Archive. TESS agrees with it within 1σ.
  - 0.134 is Triaud et al. (2010).
- **Note on S54:** 29% of its cadences were flagged, and it has only 5 complete transits.
- **Timing:** no period change (4.1 ± 3.6 ms/yr over 17.9 years). 10 published times in plain "BJD" are not used (selection rule).

### WASP-1 b
- **Established:** the shape agrees with Maciejewski et al. (2014), and the two sectors agree with each other within 1.3σ:

  | Sector | All parameters | Rp/Rs |
  |---|---|---|
  | S57 | within 1.0σ | 0.6σ |
  | S84 | within 0.6σ | 0.4σ |

- **Note: b is near 0** (0.17 ± 0.11 and 0.09 ± 0.07). This has three consequences:
  - the posterior of b is one-sided;
  - the least-squares covariance is singular at b = 0, so the Stage 4 error on b is meaningless;
  - the MCMC mixed slowly: chain/τ was 31 and 49 with 4000 steps. Both chains were lengthened to 12 000 steps (chain/τ 76 and 124). The results did not change beyond 0.1σ.
- **Timing: not a detection.** The fit gives 13.5 ± 4.9 ms/yr (2.8σ, *increasing* period) with ΔBIC 3.8, falling to 1.0 with errors scaled. An increasing period would not be tidal decay anyway.

### KELT-3 b
- **Established:** the shape agrees with Pepper et al. (2013) within 1.1σ in both sectors (S21, S48), and the two sectors agree with each other (Rp/Rs within 0.7σ).
- **Established:** the period from S21 alone (2.703252 ± 0.000042 d) is 3.2σ below the literature. The S21 ephemeris predicted S48 54 min late (3.3σ); the widened scan found all 8 transits. S48 alone gives a period within 0.6σ of the literature. The injection test gives time pulls with std 1.13 for this star, so the quoted timing errors are not too small. The cause in S21 is **open** (hypothesis: one or two transits affected by a systematic; not investigated).
- A star 3.2″ away (ΔT = 3.8, 3% of the flux) is in the TIC; SPOC removes 3.5%. Consistent.
- **Timing:** no period change (16.5 ± 13.5 ms/yr over 9.9 years).
- **Literature 2023–2026:** no claim of a period change; recent periods agree to 10⁻⁶ d (Exoplanet Watch).

### CoRoT-5 b
- **The faintest target so far** (Tmag 13.5; scatter 12,400 ppm per 2 min), in a crowded CoRoT field. SPOC attributes **49.5%** of the aperture flux to other stars (CROWDSAP 0.505); Gaia finds stars as bright as ΔT = 0.65 at 29″. Rp/Rs therefore rests on SPOC's crowding model: an error of 0.05 in CROWDSAP changes the depth by ~10% and Rp/Rs by ~5%.
- **Established:** one sector does not constrain the shape. Rp/Rs = 0.116 ± 0.014 (S6) and 0.115 ± 0.010 (S33), b = 0.47 ± 0.36 and 0.66 ± 0.28. All parameters are within 0.8σ of Raetz et al. (2019), but with errors 12–17 times theirs this agreement says little.
- **MCMC:** chain/τ was 15 with 4000 steps; the b–a/Rs degeneracy is long (τ up to 844 steps). 60,000 steps give chain/τ 71.
- **Established:** the period from S33 alone is 4.3σ from the literature (S6: 0.3σ). Injection pulls for this star have std 1.19 (19 times), so this is not explained by the quoted errors. **Open.**
- **Timing:** no period change (36 ± 23 ms/yr over 17.2 years, χ²r 0.8).
- **Literature 2023–2026:** Klagyivik et al. (2021) refined the ephemeris with S6 and S33 and found no timing variations. No later claim found.

### XO-4 b
- **Established:** Rp/Rs = 0.0856 ± 0.0004 in S20, 2.5σ below Villanueva et al. (2016); 0.0868 ± 0.0003 in S47, 0.6σ. The two sectors differ by 2.3σ. a/Rs, b, i agree within 0.8σ in both.
- **Likely cause: SPOC's crowding correction changes between sectors.** CROWDSAP is 0.956 (S20), 0.926 (S47), 0.955 (S60), 0.962 (S74). The corrected depth scales as 1/CROWDSAP, so Rp/Rs scales as 1/√CROWDSAP: √(0.956/0.926) = 1.016, which predicts 0.0870 for S47 from S20 (measured 0.0868). Equivalently, k²·CROWDSAP (≈ the uncorrected depth) is 0.007005 (S20) and 0.006970 (S47), equal within 0.5%: the light reaching the aperture did not change, SPOC's *estimate* of it did, so at least one sector's CROWDSAP is off by ~3 percentage points (S60 and S74 resemble S20, so S47 is the odd one). The light SPOC models comes from a star **44″ away (2 pixels), ΔT = 2.4 (11% of XO-4's flux)**; at that distance the modelled amount depends strongly on the aperture shape and the PSF model. Gaia finds nothing else above 0.2% within 42″. So TESS Rp/Rs for this star carries a ~1% systematic from the crowding model, larger than its statistical error.
- **b near 0** (0.15 ± 0.11): one-sided posterior; MCMC lengthened to 12,000 steps (chain/τ 28 → 68).
- **Timing: not a detection.** Published + TESS times give ΔBIC 11.1 and dP/dt = −47 ± 12 ms/yr. But:
  - the reduced χ² is 3.6; with errors scaled by √χ²r, ΔBIC falls to 0.4;
  - one published time (Villanueva et al. 2016) is 7.3σ off; without it ΔBIC is 7.7;
  - TESS alone gives the opposite sign (+206 ± 129 ms/yr).

  Same pattern as WASP-46 b: scatter between sources, not a period change. Villanueva et al. (2016) already noted a ~2000 s timing deviation in their own data that they did not consider astrophysical.
- **Literature 2023–2026:** no claim of a period change found.

### OGLE-TR-113 b
- **The faintest target (Tmag 14.7), in a very crowded field.** SPOC attributes **93.6%** of the aperture flux to other stars (CROWDSAP 0.064 in S63; 0.055–0.074 across S63, S64, S90, S99). Gaia finds 62 sources within 21″. After the correction the scatter is ~108,000 ppm per 2 min, and one transit has a signal-to-noise of only ~3–4.
- **Established:** Rp/Rs = 0.205 ± 0.015 (S63) and 0.216 ± 0.014 (S64), 4.1σ and 5.2σ above Hoyer et al. (2016, 0.1444). The two sectors agree with each other (0.6σ). a/Rs and b agree with the literature within 1.1σ, but with errors 10–20× larger.
- **Likely cause: SPOC over-corrects the dilution.** The corrected depth scales as 1/CROWDSAP, and our depth is (0.205/0.144)² ≈ 2.0× the literature's. The transit therefore suggests the target gives ~13% of the aperture light, not 6.4%. With 94% of the light from other stars, a small error in the TIC fluxes of the neighbours changes the target's share by a large factor. **Not tested:** this needs our own photometry from the pixels.
- **Stage 4:** the least-squares fit stopped at scipy's default limit (500 evaluations) without converging. A new Config option `fit_max_nfev` (default `None` = scipy default, so other planets are unchanged) was set to 20,000. The fit then converged; nothing else was changed.
- **Established: the per-transit TESS times are not valid.** Stage 8 propagates the S63+S64 ephemeris to S90 (1σ prediction 78 min, scan ±391 min). There each transit (S/N ~3) locks onto a noise minimum: the median offset is +160 min. This makes the TESS-only χ²r 32 and a spurious period change in the combined fit (−32 ± 3 ms/yr, ΔBIC 147).
- **Check: one time per sector** (`checks/sector_stacked_times.py`). All transits of a sector are fitted together against the ephemeris from the published times only. All four sectors are on that ephemeris: O − C = −0.0 ± 3.1, +0.9 ± 2.8, −1.7 ± 2.8 and +0.5 ± 3.5 min (χ² 0.5 for 4 sectors). The published times alone give −2.4 ± 5.0 ms/yr. **No period change**, in agreement with Hoyer et al. (2016: −1.0 ± 6.0 ms/yr), who rejected the earlier claim of −60 ms/yr (Adams et al. 2010).
- **For the catalogue:** this planet's per-transit TESS times should not be used. The sector-stacked times are the usable TESS measurement. Whether the catalogue gets a rule for this (e.g. a minimum per-transit S/N, fixed before looking at other planets) is open.
- Injection pulls (38 times, phases 0.22–0.78 of S63 only): std 1.31, mean +0.65. The S90 failure is not in this test, because the injections are timed within the main sector, where the prediction is good.

### KELT-16 b
- **Established:** the shape agrees with Oberst et al. (2017) within 0.5σ (S15) and 0.8σ (S41). The two sectors agree with each other.
- **Crowding:** SPOC removes 29% (CROWDSAP 0.709 in S15, 0.735 in S41). Unlike XO-4, the corrected Rp/Rs is the same in both sectors (0.1077, 0.1081), so here SPOC's change between sectors matches a real change in the light in the aperture. The 0.7″ companion (Oberst et al. 2017) is not resolved; any dilution it causes is already in the published values we compare with, as they also do not resolve it.
- **Stage 4** found a wrong local minimum (b = 0.84, a/Rs = 2.0, i = 65°) with χ²r 0.98. The MCMC, started from the literature shape, settled on b = 0.28, a/Rs = 3.24. Reported, not hidden: with a/Rs ≈ 3 the shape is weakly constrained and least squares alone is not reliable here.
- **MCMC:** chain/τ was 25 with 4000 steps; 12,000 steps give 71.
- **Timing: not a detection.** Published + TESS times give dP/dt = −17.3 ± 7.7 ms/yr (2.2σ), ΔBIC 0.5, χ²r 1.0. TESS alone: −21 ± 44.
- **Literature 2023–2026:** a 2026 study of 20 hot Jupiters (arXiv:2602.01446) finds −16.8 ± 4.5 ms/yr for KELT-16 b with ΔBIC 1.9, also not called a detection. Our value agrees with it. Mancini et al. (2022) and a 2023 CHEOPS/TESS study found no period change.

### XO-2N b
- **A wide binary:** XO-2S, of almost the same brightness, is 33″ away (ΔT = −0.03). SPOC removes 17% (CROWDSAP 0.834 in S20, 0.818 in S47).
- **Established:** Rp/Rs = 0.1047 ± 0.0010 (S20, +1.6σ from Crouzet et al. 2012) and 0.1037 ± 0.0007 (S47, +0.9σ). a/Rs, b, i agree within 1σ. As for KELT-16, the corrected Rp/Rs agrees between the sectors, so SPOC's correction is consistent here.
- **flux_err is too small by 1.68** (S20: OOT scatter 2,518 ppm, flux_err 1,535 ppm), so Stage 4 gives χ²r 3.3. Stage 6 scales the bin errors (×1.69). β = 0.99: the excess is white noise, not correlated.
- **MCMC:** chain/τ 28 → 65 with 12,000 steps.
- **Timing:**
  - Published + TESS: 7.6 ± 5.5 ms/yr, ΔBIC −2.0, χ²r 3.0. **No period change.**
  - Published times alone prefer a quadratic: −44 ± 10 ms/yr, ΔBIC 16.0 (χ²r 1.8).
  - TESS times are ~2 min **later** than the linear ephemeris of the published times, in all three sectors (sector-stacked O − C +2.4, +1.7, +2.5 min, each ± 0.3–0.4). A shrinking orbit would make them earlier.
- **Disagreement with the literature:** Yalçınkaya et al. (2024, arXiv:2403.17690) report a decay of −12.95 ± 1.85 ms/yr for XO-2 b and ask for confirmation. With TESS we find +7.6 ± 5.5, 3.5σ from their value. **Open.** Hypotheses, not tested: a timing systematic between sources (χ²r 1.8–3 even without TESS), or a different set of published times (they include their own observations).


### WASP-5 b
- **Established:** Rp/Rs = 0.1083 ± 0.0006 (S2, −1.7σ from Southworth et al. 2009) and 0.1095 ± 0.0007 (S29, −1.0σ); a/Rs, b, i within 1.5σ. Southworth et al. give no b; b = 0.397 is derived from their a/Rs and i. Triaud et al. (2010) give b = 0.37 (+0.11/−0.06), also 1.3σ from ours (0.18 ± 0.12). Crowding is negligible (CROWDSAP 0.993, 0.991).
- **MCMC:** chain/τ 32 → 74 with 12,000 steps.
- **Timing: no period change.** Published + TESS times over 20 years: 0.3 ± 1.1 ms/yr, ΔBIC −4.7 (123 times; 0.7 ± 1.2 with 112 before the v1.0 loader fix added 11 BJD_TT times). TESS alone (7 sectors, 7.9 yr): 14.8 ± 8.9.
- **A constant offset:** in all seven sectors the stacked TESS times are 1.6–2.2 min **earlier** than the linear ephemeris of the published times alone (χ² 75 for 7 sectors). The offset does not grow with time, so it is not a period change: the published-only ephemeris is shifted, or the published times carry a timing offset. Open; the same size as XO-2N's offset (+2 min, but later).

### XO-5 b
- **BLS needed a wider period range** (`period_range=(1.0, 5.0)`; P = 4.19 d is outside the default 0.5–3 d). The first run without it locked on P/2 and was discarded; it is the same setting as for XO-4 b and CoRoT-5 b.
- **Shape:** Rp/Rs = 0.0984 ± 0.0010 (S47, −2.4σ from Burke et al. 2008), a/Rs = 11.4 ± 0.4 (+1.7σ), b = 0.24 ± 0.16 (−1.7σ). S60 gives the same (0.1000, 11.27, 0.25). Smith (2015) give b = 0.55 ± 0.03, 2.0σ from ours. **Likely** the b–a/Rs–k correlation: a more central transit needs a larger a/Rs and a smaller k for the same duration and depth. Only 5 transits per sector; reported, not resolved.
- **MCMC:** chain/τ 28 → 72 with 12,000 steps.
- **Timing:** 21 ± 15 ms/yr (ΔBIC −1.5), no change. Stacked O − C against the published ephemeris: +1.5 ± 0.5 and +2.5 ± 0.6 min (χ² 4.9 for 2).

### XO-1 b
- **BLS:** same period-range fix as XO-5 b.
- **Rp/Rs:** 0.1293 ± 0.0006 (S24) and 0.1307 ± 0.0008 (S51): −4.3σ and −2.0σ from Torres et al. (2008, 0.1326 ± 0.0005), but 1.9σ and 0.1σ from Holman et al. (2006, 0.1310 ± 0.0006) and within 1.1σ of a TESS analysis (Patel & Espinoza 2022, 0.1315). Crowding is small (CROWDSAP 0.974, 0.981). The published values differ among themselves by more than their errors; ours sits inside their spread.
- **MCMC:** chain/τ 28 → 61 with 12,000 steps.
- **Timing: not a detection.** Published + TESS: −9.8 ± 3.0 ms/yr (3.3σ), ΔBIC 6.3, χ²r 3.2. With errors scaled by √χ²r: −9.8 ± 5.3, ΔBIC −1.2. Published times alone: +18 ± 11. The χ²r of 3.2 comes from the 94 published times (χ²r 3.4 alone), not from TESS.

### TrES-5 b
- **Established:** the shape agrees with Maciejewski et al. (2016) within 1.3σ in S41 (Rp/Rs 0.1387 ± 0.0024, −1.3σ; a/Rs 5.91 ± 0.33; b 0.63 ± 0.06) and within 1.8σ in S55 (Rp/Rs 0.1365 ± 0.0030). Our errors are 3–4× larger than theirs (Tmag 12.9).
- **flux_err is slightly too large** (S41: 6,813 ppm against an out-of-transit scatter of 6,014 ppm), so Stage 4 gives χ²r 0.72. Errors are not scaled down (the pipeline scales only up).
- **Crowding:** SPOC removes 8.8% in S41 and 2.3% in S55 (CROWDSAP 0.912, 0.977). If the true dilution is the same, the S41 correction would make Rp/Rs larger by up to 3.5%; the two sectors differ by 1.6% (0.6σ). Not resolved with these errors.
- **MCMC:** 12,000 steps set from the start (6 of the 9 previous planets needed it); chain/τ 163 (S41), 53 (S55).
- **Timing: not a detection, but not settled.**
  - Published + TESS (179 times, 14.9 yr): −8.1 ± 1.8 ms/yr, ΔBIC 14.3, but χ²r 44.5.
  - The χ²r comes almost entirely from **one published time** (Sokov et al. 2018, epoch −1905 from our T0): 81 min (87σ) before the linear ephemeris. An offset of 81 min is not physical for this system; **likely** an entry error (date or epoch) in the source or in the compiled table. Not checked against the original paper. The time is kept in the "as published" fit and reported here.
  - Without it and one more 5.7σ point: −7.0 ± 1.8 ms/yr, ΔBIC 9.5, χ²r 1.3; with errors scaled by √χ²r (×1.15): ΔBIC 6.0. Also removing the earliest time (2011): −6.8 ± 1.9, ΔBIC 8.4.
  - TESS alone (123 times, 3.3 yr): −232 ± 72 ms/yr (3.2σ, ΔBIC 5.6). This is 30× the long-baseline value and cannot be the same effect; **likely** sector-to-sector timing scatter. The stacked sector times against the published ephemeris are −1.0 to +0.3 min (χ² 14.9 for 8 sectors).
- **Literature 2023–2026:** Ivshina & Winn (2022) reported −17.5 ms/yr; Rothmeier et al. (2025, "Doomed Worlds II", arXiv:2512.13937), with 14 new ground-based transits and S75–S84, find the data well described by a constant period, and report that the trend disappears when one early transit time is removed. **Partial disagreement:** in our compiled set, removing the earliest time does not remove it (ΔBIC 14.1); removing the 81-min time does bring it below ΔBIC 10, but −7.0 ± 1.8 ms/yr remains at 3.9σ. Their dataset includes ground-based times that ours does not. **Hypothesis**, not tested: their "early transit" is the same 81-min entry.

### OGLE-TR-56 b
- **Not detected in TESS.** The planet is real (discovered by OGLE in 2002, confirmed by radial velocities); TESS cannot see it.
- **A target-selection bug found first.** For Sector 39 MAST returns two SPOC light curves for the name: TIC 1425441230 (Tmag 18.7, 2″ away) and TIC 1425441246 (Tmag 15.4, the star). `download()` took the first, so the first run analysed the wrong star. The pipeline now stops when a name gives more than one TIC, unless `Config(tic=...)` is set (`Run._select_target`, used by the notebook stages and by `checks/sector_stacked_times.py` and `checks/gaia_neighbours.py`; 3 unit tests). All 27 targets were re-checked: OGLE-TR-56 is the only one with two TIC entries, so no earlier result is affected.
- **With the right star:** SPOC attributes **99.3%** of the aperture flux to other stars (CROWDSAP 0.0072 in S39; 0.011 and 0.018 in S91, S92), in a Galactic-bulge field. After the correction one 2-min point scatters by ~600,000 ppm (60%), against a published depth of ~1%. BLS finds P = 0.58 d instead of 1.21 d; the shape (Rp/Rs 0.29, the fit bound), the transit times and the "period change" are fitted to noise. **The notebook is kept as run and marked invalid at the top.**
- **Is the transit there at all?** (`checks/forced_depth.py`, new). The published shape (Torres et al. 2008) is placed at the ephemeris of the published times (1σ 1.0–1.2 min at the TESS epochs), and only its amplitude A is fitted (A = 1: published depth; A = 0: no transit):
  - S39 −2.4 ± 2.5, S91 +4.5 ± 2.4, S92 +5.2 ± 2.6; combined **A = 2.4 ± 1.4** (1.7σ from 0, 1.0σ from 1).
  - The error on A is larger than the whole expected signal: the data cannot tell a transit from no transit.
  - Controls with the same script: WASP-104 b gives A = 1.01 ± 0.01; OGLE-TR-113 b gives A = 2.16 ± 0.09, which confirms independently its depth ≈ 2× the literature (see [OGLE-TR-113 b](#ogle-tr-113-b)).
- **For the catalogue:** no TESS times for OGLE-TR-56 b. A rule fixed in advance (e.g. a minimum expected signal-to-noise per sector, computed from CROWDSAP, Tmag and the published depth) would have flagged it before the analysis; open for v1.0.

### WASP-104 b
- **Established:** the shape agrees with Chen et al. (2021, K2) within 1.3σ in S45 (Rp/Rs 0.1216 ± 0.0014, +1.3σ; a/Rs 6.47 ± 0.23; b 0.724 ± 0.024) and within 0.5σ in S46 (0.1188 ± 0.0021). It also agrees with Smith et al. (2014: a/Rs 6.52, b 0.724, i 83.63). Chen et al.'s errors are 10–20× smaller than ours, so the comparison tests our values, not theirs.
- **flux_err is too small by 1.38** (S45: scatter 3,205 ppm, flux_err 2,317 ppm), so Stage 4 gives χ²r 1.98 and Stage 6 scales the bin errors (×1.34; S46 ×1.67). β = 1.05 (S45), 0.92 (S46): the excess is white noise.
- **Crowding:** SPOC removes 33% in S45 and 29% in S46 (CROWDSAP 0.666, 0.711). Rp/Rs is 2.4% larger in S45; the CROWDSAP change alone predicts up to 3.3% if the true dilution is the same in both sectors. Same pattern as XO-4 b, here at 1.1σ. Gaia finds two bright stars 29″ away (one brighter than WASP-104 itself), 1.4× the target's flux within 42″. **Likely:** an aperture edge near them moves a large share of light in or out between sectors.
- **Timing: no period change.** Published + TESS (107 times, 8.8 yr): 2.2 ± 3.2 ms/yr, ΔBIC −4.2, χ²r 1.4. The two TESS sectors are one season apart, so TESS alone does not constrain dP/dt. Stacked sector times against the published ephemeris: +0.1 ± 0.3 and +0.5 ± 0.3 min (χ² 2.1 for 2).
- **Literature:** Chen et al. (2021) and Močnik et al. (2018) found no timing variations; no claim of a period change found.

### CoRoT-2 b
- **The host is young and spotted** (rotation ≈ 4.5 d, few-percent modulation in CoRoT). β = 2.04 in S54 (time-correlated noise), O − C χ²r 3.75 over 7 transits; Stage 6 scales the bin errors ×1.10.
- **Shape:** Rp/Rs 0.1645 ± 0.0007 (S54) and 0.1629 ± 0.0005 (S81), 2.5σ and 4.8σ below Alonso et al. (2008, 0.1667 ± 0.0006); b 0.09 ± 0.07 against 0.253 ± 0.012 (derived from their a/Rs and i), 2.2σ; a/Rs within 1.3σ. Published Rp/Rs values range from 0.161 (Öztürk & Erdem 2019) to 0.168 (Bruno et al. 2016), a spread of 4% that is several times their quoted errors: **established** that the literature itself does not agree at our level. **Hypotheses** (not tested): spot coverage differs between epochs (unocculted spots deepen the transit, and their contrast is lower in the red TESS band); different handling of contamination (SPOC removes 24% in S54 and 21% in S81, CROWDSAP 0.762, 0.788).
- **Crowding:** the CROWDSAP change predicts S54 up to 1.7% larger than S81 if the true dilution is the same; measured 1.0% (1.9σ). Same direction as XO-4 b and WASP-104 b.
- **Timing: the ΔBIC 491 comes from one block of published times.**
  - Published + TESS (135 times, 19.1 yr): −36.0 ± 1.6 ms/yr, ΔBIC 491, χ²r 55; 59 of 117 published times lie > 5σ from the fit. With errors scaled by √χ²r: ΔBIC 4.1.
  - 79 of the published times fall in the CoRoT observing run (2007 May–Oct; median error 13 s). They scatter by χ²r 73 about their own straight line and carry 88% of the χ².
  - **Without them** (56 times, 19.1 yr): −3.8 ± 2.5 ms/yr, ΔBIC −1.7. Against the ephemeris from the other published times, the stacked TESS sector times are −0.2 ± 1.3 min (S54) and +0.0 ± 0.9 min (S81).
  - **Likely:** the CoRoT-era errors are underestimated, e.g. by spot crossings that distort single transits. The same conclusion was reached by the "Doomed Worlds I" survey (arXiv:2404.07339), where the signal disappeared when the CoRoT points were removed. No period change is claimed here.
- **TESS alone** (18 times, 2.1 yr): −1240 ± 1660 ms/yr, no constraint.

### WASP-11 b
- **Shape:** Rp/Rs 0.1282 ± 0.0007 (S42) and 0.1283 ± 0.0004 (S58), 3.3σ and 3.6σ below Bakos et al. (2009, 0.1332 ± 0.0013); 2.5σ below Kokori et al. (2023, 0.131 ± 0.0008). a/Rs, b, i within 1.2σ. The two sectors agree (0.1σ).
- **Contamination is not the obvious cause:** SPOC removes 3–5% (CROWDSAP 0.972, 0.955, 0.951). But the star has a low-mass companion (WASP-11 B, found by adaptive optics, Ngo et al. 2015) that Gaia DR3 does not resolve, so SPOC cannot remove it. **Hypothesis:** an unremoved companion contributing 7.4% of the light in the TESS band (relative to the band of Bakos et al.) would explain the whole difference; a red M dwarf contributes more in TESS than in bluer bands. Not tested: needs the companion's TESS-band flux. **Update with Gaia DR4:** DR4 resolves the companion (0.4″ from the primary, same parallax), ΔT ≈ 2.3 (no BP−RP for it, so the colour is assumed), i.e. ~11% of the TESS-band light. Since the companion was found in 2015, Bakos et al. (2009) did not remove it either, and a red companion dilutes a red ground-based band too: it may explain only part of the difference with them. **Likely:** both TESS and published Rp/Rs are biased low; corrected for 11%, the TESS value would be ≈ 0.136.
- **Noise:** flux_err matches the scatter (1,716 vs 1,689 ppm); χ²r 0.91, β 0.98.
- **Timing: no period change.** Published + TESS (35 times, 16.9 yr): 6.6 ± 5.8 ms/yr, ΔBIC −2.3. TESS alone (15 times, 3.2 yr): −317 ± 134 ms/yr (2.4σ, ΔBIC 2.9), not significant. Stacked sector times against the published ephemeris: +1.1, +1.9, +1.7 ± 0.2 min (prediction 1σ 0.9–1.1 min, χ² 7.0 for 3): a common offset within the ephemeris uncertainty.
- **Literature:** a 2026 study (arXiv:2604.05570) analyses the transit timing of WASP-11 b; not yet compared here.

### HAT-P-8 b
- **Shape:** Rp/Rs 0.0916 ± 0.0002 (S56) and 0.0898 ± 0.0002 (S83), 3.9σ and 5.9σ below Latham et al. (2009, 0.0953 ± 0.0009); a/Rs, b, i within 1.6σ.
- **The two sectors disagree by 6σ** (2.0% in Rp/Rs), and SPOC applied the same crowding correction to both (CROWDSAP 0.9986, 0.9987). **Established:** the difference is not a change in the crowding correction. Gaia DR3 and DR4 show no source within 21″ (RUWE 1.02). The cause is **open** (hypotheses, not tested: a systematic in one sector's detrending; an unresolved companion would bias both sectors alike, not one).
- **Noise:** β 1.38 (1.35 out of transit), so some time-correlated noise.
- **Timing: no period change.** Published + TESS (54 times, 16.8 yr): −9.9 ± 7.2 ms/yr, ΔBIC −2.1. One published time (Mancini et al. 2013) lies 8.8σ from the fit (kept); without it −14.9 ± 7.2. The S56 ephemeris predicted S83 14 min late (1σ 17.5 min); the widened scan found all 6 transits.

### Qatar-1 b
- **Shape:** all parameters within 0.9σ of Collins et al. (2017) in S17; S21 Rp/Rs 1.9σ below. β 1.02, scatter/flux_err 0.98: white noise.
- **Data:** 20 SPOC 120-s sectors (near the northern ecliptic pole), 295 timed transits over 5.2 years. TESS alone: 5.0 ± 7.6 ms/yr, χ²r 1.04, ΔBIC −5.3.
- **With published times (378, 13.7 yr): ΔBIC 27, but not robust.**
  - +5.4 ± 0.9 ms/yr (an *increasing* period), χ²r 6.9.
  - Errors scaled by √χ²r: 5.4 ± 2.5, **ΔBIC −1.2**.
  - Six published times lie 6–40σ off (kept); five come from one paper (Mislis et al. 2015, MNRAS, 9 s errors). Without them χ²r 1.06 and ΔBIC 8.9, below the threshold of 10 fixed in advance.
  - The published times alone disagree with each other (χ²r 24).
  - **Established:** with the errors as published, a constant period does not fit. **Likely:** underestimated errors on a few published times, not a period change. No period change is claimed.
- **Injection:** 55 times, pull std 0.94 ± 0.09.

### HAT-P-36 b
- **Shape:** S22 within 1.9σ of Bakos et al. (2012) in all four parameters; S49 Rp/Rs 0.1228 ± 0.0005, 3.3σ above (0.1186 ± 0.0012). The two sectors differ by 2.6σ; CROWDSAP 0.985 and 0.983. Not resolved here.
- **Timing: no period change.** Published + TESS (77 times, 13.2 yr): 1.8 ± 2.6 ms/yr, ΔBIC −3.9, χ²r 1.4. TESS alone (42 times, 4.1 yr) −14 ± 25.

### HAT-P-16 b
- **Shape:** all parameters within 1.8σ of Buchhave et al. (2010) in S17; S57 Rp/Rs 1.3σ.
- **Crowding:** the largest correction among these planets after Qatar-1 (CROWDSAP 0.84): neighbours 21–54″ away with ΔT 1.8–2.9. The SPOC correction is applied; the shape still agrees.
- **Timing: no period change.** Published + TESS (51 times, 15.3 yr): −10.2 ± 4.5 ms/yr (2.3σ, ΔBIC 1.3); with errors scaled −10.2 ± 7.8. The published times alone give −328 ± 83 ms/yr (ΔBIC 12.4) over 1.6 yr, against a 15-year baseline with TESS: a short-baseline effect of a few points, not supported by the full set.

### WASP-10 b
- **Shape:** all parameters within 1.7σ of Johnson et al. (2009) in S56; S83 Rp/Rs 3.9σ below. The two sectors differ by 2.4σ (0.1569 vs 0.1540) at the same crowding correction (CROWDSAP 0.996, 0.995). **Hypothesis:** the K5 host is spotted (literature), and changing spot coverage changes the depth.
- **Timing: a constant period does not fit, but the evidence is an offset between eras.**
  - Published + TESS (56 times, 17.1 yr): −22.2 ± 3.0 ms/yr, ΔBIC 50.9; with errors scaled by √χ²r still ΔBIC 16.3. No point beyond 5σ.
  - The published times alone (41, 2007–2017) show no curvature: −33 ± 18 ms/yr, ΔBIC −0.4.
  - Sector-stacked TESS times (`checks/sector_stacked_times.py`) against the ephemeris of the published times: **−4.1 ± 0.2 min (S56, 2022) and −4.8 ± 0.2 min (S83, 2024)**, prediction 1σ 0.5–0.6 min. Both sectors are early by nearly the same amount; the change between them (0.7 ± 0.3 min in two years) is far smaller than the offset.
  - **Established:** the published times and TESS do not fit one constant period within their errors. **Likely:** this is a shift between the two eras, not a measured curvature (the same pattern as XO-2N b and TrES-5 b). **Hypotheses (not tested):** a timing systematic in the published times (spot crossings, which were discussed for this star in the literature), or a real timing variation, e.g. light travel time across a wide orbit with a companion. Two TESS sectors cannot separate these.
- **Literature:** Maciejewski et al. (2011, arXiv:1009.4567; 2011, arXiv:1109.4749) reported periodic timing variations and proposed a second planet near the 5:3 resonance. Barros et al. (2013, arXiv:1301.3760) traced that signal to two badly normalised transits and attributed the remaining residuals to spot crossings; no companion. No paper found reports a TESS-era offset or a quadratic term, so the −4 to −5 min offset has no published comparison. Barros et al. support the spot hypothesis above as a mechanism, not as a measurement of this offset. (Read from the arXiv abstracts only.)

### WASP-41 b
- **Shape:** Rp/Rs 0.1344 ± 0.0005 (S10) and 0.1352 ± 0.0004 (S37), 2.8σ and 1.8σ below Southworth et al. (2016, 0.1365 ± 0.0006); a/Rs, b, i within 1σ (b derived as a/Rs cos i from their a/Rs and i).
- **Noise:** β 1.67 (1.56 out of transit), scatter/flux_err 1.16: time-correlated noise, as for HAT-P-20 b and WASP-28 b. The host is an active G8 star (literature: rotational modulation).
- **Timing: no period change.** Published + TESS (46 times, 19.0 yr): 5.2 ± 2.7 ms/yr, ΔBIC −0.1, χ²r 3.9. Two published times (Southworth et al. 2016) lie 5–6σ off (kept); without them 2.6 ± 2.7.
- **Injection:** time-pull mean −1.1 at three of four phases (7 times each, std 0.9–1.2): the recovered times are biased by about 1σ there. Small sample; reported.

### HAT-P-23 b
- **Shape:** Rp/Rs 0.1120 ± 0.0009 (S54) and 0.1134 ± 0.0009 (S55), 3.3σ and 2.3σ below Bakos et al. (2011, 0.1169 ± 0.0012); a/Rs, b, i within 1.8σ.
- **Noise:** β 1.76 (1.80 out of transit), scatter/flux_err 1.14; injection time pulls std 1.38 ± 0.11: the timing errors of this star are about 40% too small.
- **Timing: no period change over 16 years:** 0.6 ± 1.4 ms/yr (95 times), ΔBIC −4.4, stable in every variant. The ultra-short period (1.21 d) makes it a decay candidate in principle; nothing is seen.

### WASP-48 b
- **Shape:** Rp/Rs 0.0934 ± 0.0009 (S23) and 0.0932 ± 0.0009 (S26), 2.1σ and 2.2σ below Ciceri et al. (2015); a/Rs, b, i within 1.2σ (b derived from their a/Rs and i). The host is a slightly evolved F star (log g 4.1).
- **Timing:** 17 TESS sectors, 156 transits. Published + TESS (186 times, 14.3 yr): 5.6 ± 4.2 ms/yr, ΔBIC −3.5. Five published times (Ciceri et al. 2015) lie 5–10σ off (kept); without them χ²r drops from 3.0 to 1.5 and dP/dt is unchanged (5.8 ± 4.3).

### TrES-3 b
- **Shape:** grazing transit (b = 0.875 ± 0.024 in S25, 0.836 ± 0.009 in S26), so Rp/Rs is poorly constrained in S25 (0.174 ± 0.011); S26 gives 0.163 ± 0.003. a/Rs 2.3σ below Sozzetti et al. (2009) in S25, within 0.3σ in S26. At this impact parameter Rp/Rs, b and a/Rs are strongly correlated.
- **The literature period:** Sozzetti et al. give no period error in the archive, so `lit_P` is a fit to the 172 published times (error scaled by √χ²r); written in the notebook Config.
- **One published time is ~14 h off.** In the Ivshina & Winn table, one time attributed to 2021AJ....162...18S (epoch −346) lies +1434σ (~828 min) from all others. Kept, as every point is; it alone gives the full-set fit χ²r 6913, so that fit (−0.2 ± 0.4 ms/yr) is meaningless and shown in brackets. In the table the time is epoch 1365 (table numbering), 2458607.3519; its neighbour from the same paper, epoch 1308 (2458533.47377), predicts 2458607.9264 for epoch 1365, so the entry is 0.574 d = 0.44 P early. The offset is not a whole number of periods, so it is not a wrong epoch number. **Hypothesis:** a typo in the mid-time (in the table or the paper), not a real event. Not checked: the bibcode could not be resolved to a paper from here (ADS lookup and web searches failed, 2026-12-24).
- **Timing: no period change.** Without the 22 points > 5σ: 0.6 ± 0.9 ms/yr, χ²r 1.7 (279 times, 17.3 yr). TESS alone (129 transits in 7 sectors, 4.2 yr): 3.7 ± 13.8 ms/yr.

### TrES-2 b
- **Shape:** S26 within 1.5σ of Holman et al. (2007) in all parameters; S40 Rp/Rs 0.1210 ± 0.0010, 3.0σ below. The two sectors differ by 3.3σ; CROWDSAP 0.965 and 0.956 accounts for only ~0.5% in Rp/Rs of the 3.7%.
- **Companion:** Gaia DR4 resolves a source 1.2″ away (ΔT 3.9, ~2.7% of the light; DR3 does not list it), consistent with the companion found by adaptive optics (Daemgen et al. 2009). SPOC cannot remove a source its catalogue does not list, so both sectors are diluted by it alike (it cannot explain the difference between sectors).
- **Timing: no period change.** Published + TESS (191 times, 18.1 yr, many from Kepler): −3.6 ± 1.5 ms/yr (2.3σ, ΔBIC 0.2); with errors scaled −3.6 ± 2.6. TESS alone (92 transits, 10 sectors): −16 ± 39.

### HAT-P-5 b
- **Shape:** all parameters within 1.1σ of Bakos et al. (2007) in S26; S40 a/Rs 2.4σ and b 2.2σ (b 0.16 vs 0.43): TESS prefers a more central transit, as for XO-5 b.
- **Timing: no period change.** Published + TESS (77 times, 17.1 yr): 4.1 ± 4.4 ms/yr, ΔBIC −3.5. The S26 ephemeris predicted S40 17 min late (1σ 22 min); the widened scan found all 10 transits.

---

## Pipeline checks: injection-recovery and red noise
Agreement with the literature is a check, not proof that the quoted errors are right. Two tests on all planets so far (15, extended to 18 with batch 4, 21 with batch 5 and 24 with batch 6 26 with batch 7 28 with batch 8 and 39 with the pool completion; OGLE-TR-56 b, not detected, is left out) (main sector, notebook Config unchanged):

- **Injection-recovery** (`checks/injection_recovery.py`). The real transits are divided out with the saved MCMC model. A planet of exactly that shape is injected at four other phases (0.22, 0.28, 0.72, 0.78 P; away from the transit and the secondary eclipse). Stages 1–6 then run unchanged on real TESS noise with known truth. Pull = (recovered − true) / quoted error, which should scatter with standard deviation 1.
- **Red-noise β** (`checks/red_noise_beta.py`, Winn et al. 2008 time averaging over 10–30 min bins of the unbinned residuals). β = 1 means white noise. From now on Stage 7 prints β and saves it in the results JSON. It is reported only; no error is changed by it.

| Planet | Injected times | Std of time pulls | β (all) | β (out of transit) | Scatter / flux_err |
|---|---|---|---|---|---|
| HAT-P-12 b | 17 | 1.15 ± 0.20 | 1.02 | 1.09 | 0.99 |
| HAT-P-20 b | 31 | 1.07 ± 0.14 | 1.77 | 1.74 | 1.17 |
| TrES-1 b | 23 | 1.51 ± 0.23 | 1.41 | 1.26 | 1.12 |
| WASP-12 b | 85 | 1.12 ± 0.09 | 1.02 | 1.04 | 0.97 |
| WASP-19 b | 106 | 1.23 ± 0.09 | 1.37 | 1.42 | 1.03 |
| WASP-1 b | 40 | 1.30 ± 0.15 | 1.09 | 0.99 | 1.00 |
| WASP-28 b | 19 | 0.73 ± 0.12 | 2.32 | 2.42 | 1.46 |
| WASP-2 b | 22 | 1.14 ± 0.18 | 1.55 | 1.27 | 1.07 |
| WASP-33 b | 66 | 2.37 ± 0.21 | 2.67 | 2.67 | 4.19 |
| WASP-36 b | 47 | 0.94 ± 0.10 | 1.03 | 0.99 | 0.94 |
| WASP-3 b | 52 | 1.13 ± 0.11 | 1.12 | 1.10 | 1.05 |
| WASP-43 b | 102 | 1.14 ± 0.08 | 1.28 | 1.36 | 1.02 |
| WASP-46 b | 70 | 1.00 ± 0.08 | 1.12 | 1.01 | 0.94 |
| WASP-4 b | 77 | 0.97 ± 0.08 | 1.04 | 1.05 | 0.97 |
| XO-3 b | 30 | 1.23 ± 0.16 | 1.00 | 1.01 | 1.01 |
| KELT-3 b | 35 | 1.13 ± 0.14 | 1.16 | 1.11 | 1.12 |
| CoRoT-5 b | 19 | 1.19 ± 0.20 | 1.00 | 0.96 | 0.94 |
| XO-4 b | 24 | 0.76 ± 0.11 | 1.11 | 1.01 | 1.06 |
| OGLE-TR-113 b | 38 | 1.31 ± 0.15 | 1.10 | 1.06 | 0.93 |
| KELT-16 b | 75 | 1.10 ± 0.09 | 1.20 | 1.06 | 1.04 |
| XO-2N b | 36 | 1.13 ± 0.14 | 0.99 | 1.04 | 1.68 |
| WASP-5 b | 64 | 1.02 ± 0.09 | 1.06 | 1.01 | 0.97 |
| XO-5 b | 22 | 1.06 ± 0.16 | 0.97 | 1.00 | 0.95 |
| XO-1 b | 21 | 0.95 ± 0.15 | 1.12 | 1.09 | 1.15 |
| TrES-5 b | 70 | 0.94 ± 0.08 | 1.11 | 1.06 | 0.91 |
| WASP-104 b | 50 | 1.19 ± 0.12 | 1.05 | 1.02 | 1.38 |
| CoRoT-2 b | 30 | 1.39 ± 0.18 | 2.04 | 2.10 | 1.30 |
| WASP-11 b | 19 | 0.95 ± 0.16 | 0.98 | 1.04 | 1.02 |
| HAT-P-8 b | 36 | 1.05 ± 0.13 | 1.38 | 1.35 | 1.05 |
| Qatar-1 b | 55 | 0.94 ± 0.09 | 1.02 | 1.07 | 0.98 |
| HAT-P-36 b | 70 | 1.08 ± 0.09 | 1.22 | 1.14 | 1.03 |
| HAT-P-16 b | 25 | 1.01 ± 0.15 | 0.99 | 1.04 | 1.03 |
| WASP-10 b | 36 | 1.07 ± 0.13 | 1.11 | 0.96 | 1.01 |
| WASP-41 b | 28 | 1.02 ± 0.14 | 1.67 | 1.56 | 1.16 |
| HAT-P-23 b | 77 | 1.38 ± 0.11 | 1.76 | 1.80 | 1.14 |
| WASP-48 b | 38 | 1.21 ± 0.14 | 1.01 | 0.97 | 1.00 |
| TrES-3 b | 73 | 1.23 ± 0.10 | 1.22 | 1.23 | 1.00 |
| TrES-2 b | 36 | 0.86 ± 0.10 | 1.03 | 0.97 | 1.03 |
| HAT-P-5 b | 36 | 1.19 ± 0.14 | 1.16 | 1.17 | 1.03 |

![Injection-recovery](figures/checks/injection_recovery.png)

**Established:**
- Transit times are unbiased: the mean time pull is +0.02 over 1800 injected transits (39 planets).
- Pooled over all planets, the transit-time errors are about 20% too small: the pull std is 1.20 (1.21 for the first 28, 1.21 for the first 26, 1.22 for the first 24, 1.24 for the first 21, 1.25 for the first 18, 1.27 for the first 15).
- For WASP-33 b (pulsations) the time errors are 2.4× too small, even after the per-transit χ² scaling. The errors on Rp/Rs and P are also about 2× too small there (pull rms 2.0 and 2.05).

**Likely:**
- A small shape bias: mean pulls −0.14 (Rp/Rs), +0.17 (a/Rs) and −0.13 (b) over 156 injections (39 planets). These injections are not independent (4 per planet share noise and truth), so this is not yet significant. If real, it is a fraction of 1σ.
- The pooled time-error excess is driven by a few planets. In the others the pulls are consistent with 1.

**Hypothesis:** β is a poor predictor of the timing errors (correlation r = 0.51). HAT-P-20 b and WASP-28 b have β ≈ 1.8–2.4 also out of transit, so it is not a model mismatch, yet their time pulls are ≈ 1 or below. Two possible reasons:
- correlated noise on 10–30 min scales that is mostly slow (a baseline shift) and moves the mid-time little;
- for WASP-28 b, the per-transit χ² scaling already inflates the errors by 1.2–1.5.

The injection test measures the timing errors directly; β does not.

**Not changed yet:** no published error has been changed. Whether to inflate the catalogue times per planet by the injection pull std is a decision for the homogeneous catalogue (v1.0).

### Unit tests and reproducibility
- **Unit tests** (`tests/test_pipeline.py`, run with `.venv\Scripts\python.exe -m pytest tests -q`). There are 23 tests, each against an independent result:
  - the transit model with u1 = u2 = 0 matches the exact circle-overlap area to 0.2% of the depth, for k 0.05–0.15 and b 0–0.95;
  - a small planet at the disc centre has depth k²/(1 − u1/3 − u2/6);
  - the model is flat outside first and last contact and has no secondary eclipse;
  - the phase formula wraps correctly and binning uses 1/σ² weights;
  - β is 1 for white noise;
  - transit times from a seeded simulation are unbiased, with pull std between 0.8 and 1.2;
  - an injected dP/dt is recovered;
  - target selection refuses to guess when a name gives several TIC IDs, and keeps only the TIC set in `Config(tic=...)` (added after OGLE-TR-56 b).
- **Reproducibility** (`checks/reproducibility.py`). All 15 planet notebooks were re-executed from a clean kernel. Every number in the 56 results files is **identical** to the committed version (largest relative difference 0), and so are all transit times. The only change is the new `beta_red` keys from Stage 7.

### Gaia DR3 neighbours (report only)
`checks/gaia_neighbours.py` lists, for every target:
- the target's RUWE;
- the Gaia DR3 sources within 63″ (3 pixels), with TESS magnitudes from Stassun et al. (2019);
- the SPOC CROWDSAP.

Output: `results/gaia_neighbours.csv`. No fit uses it.

The neighbour flux sums are **upper limits**: every star inside the radius is counted in full, while SPOC uses the real aperture and PRF.

- **WASP-2: RUWE 1.57 (> 1.4).** This independently points to an unresolved companion, consistent with the known 0.76″ star (see [WASP-2 b](#wasp-2-b)).
- **WASP-36: neighbour flux 5.2% within 21″, while SPOC removes 0.7%.** All neighbours are in the TIC (closest 4.8″, Tmag 16.49 = 1.9% of the target). With the aperture taken into account, at most ~1% may be unaccounted, which is ≤ 0.5% on Rp/Rs. That is far below the 5% disagreement with Smith et al. (2012), so it does not explain it.
- **HAT-P-20:** neighbour flux 21.2% within 21″ and 1 − CROWDSAP 21.3%. The two agree.
- **XO-4:** a star 44″ away (ΔT 2.4) is outside the 21″/42″ sums but explains SPOC's 4–7% crowding correction and its change between sectors (see [XO-4 b](#xo-4-b)). Since batch 4 the check also prints the 63″ sum and every neighbour within 3 mag beyond 21″.
- **CoRoT-5:** crowded field; neighbours within 42″ add up to 2× the target's flux, and SPOC removes 49.5%.
- **OGLE-TR-113:** 62 sources within 21″ (5.4× the target's flux; 32× within 42″); SPOC removes 93.6%. The transit depth suggests SPOC removes too much (see [OGLE-TR-113 b](#ogle-tr-113-b)).
- **KELT-16:** 13 sources within 21″ (12% of the target's flux; 122% within 42″); SPOC removes 29%.
- **XO-2N:** XO-2S at 33″ (ΔT −0.03); SPOC removes 17%.
- **WASP-5, XO-5, XO-1:** no source within 21″ that matters (≤ 0.1% of the target's flux); RUWE 1.07, 1.12, 1.00. SPOC removes 0.7%, 1.4% and 2.6%.
- **TrES-5:** 4 faint sources within 21" (2.6% of the target's flux); a star 45" away (ΔT +0.87) is outside 42". SPOC removes 8.8% (S41) and 2.3% (S55). RUWE 0.92.
- **WASP-104:** two bright stars 29" away (ΔT −0.21, i.e. brighter than the target, and +1.74); together 1.4× the target's flux within 42". They explain SPOC's 29–33% correction and its change between sectors (see [WASP-104 b](#wasp-104-b)). RUWE 0.94.
- **OGLE-TR-56:** 187 sources within 21" (51× the target's flux; 210× within 42"); SPOC removes 99.3%. The transit is not detected (see [OGLE-TR-56 b](#ogle-tr-56-b)).
- **CoRoT-2:** the known neighbour 4.3″ away (ΔT +2.84) and 25 fainter sources within 21″ (18% of the target's flux); SPOC removes 24%. RUWE 0.90.
- **WASP-11: RUWE 3.60 (> 1.4).** It points to the close companion (Ngo et al. 2015), which DR3 does not resolve; DR4 does (see [Gaia DR4](#gaia-dr4-close-companions-and-acceleration-report-only)).
- **All other stars:** RUWE < 1.4 and no flag.

**A pipeline bug found on the way:** in one WASP-1 injection the χ² around a transit minimum was not convex. The fitted parabola then had c₂ < 0, the mid-time error was NaN, and the ephemeris fit failed. Such a transit is now skipped, like a minimum at the scan edge. No saved transit-time file contained a NaN, so no published result changes.

---

### Gaia DR4: close companions and acceleration (report only)
Gaia DR4 (released 2026-12-02, 66 months of data) is used in two report-only checks; no fit uses them, and the DR3 tables above are unchanged.

`checks/gaia_neighbours.py --dr4` (output `results/gaia_dr4_neighbours.csv`): the same neighbour check with DR4. DR4 resolves close pairs that DR3 showed only as a high RUWE.
- **WASP-11:** companion resolved at 0.4″ (DR3: RUWE 3.6), ~11% of the TESS-band light; see [WASP-11 b](#wasp-11-b).
- **WASP-2:** the known 0.76″ companion is resolved (ΔT 4.4, 1.7% of the light). This agrees with the R-band share (1.76%) and confirms that it explains only part of the Rp/Rs difference ([WASP-2 b](#wasp-2-b)).
- **WASP-12:** the known companions at 1.1″ (ΔT 4.0, 2.4%); timing only is used for this planet.
- **TrES-1, WASP-33:** new sources within 3″ that are 8–10 mag fainter (< 0.1%): no effect.
- **HAT-P-20:** DR4 lists the known 6.9″ neighbour as three sources near 5.8″ (RUWE 19–56 or missing), which doubles the summed neighbour flux (0.47 vs 0.21 in DR3). **Likely** duplicate entries; not used.
- **OGLE-TR-56:** in the bulge field the brightest DR4 source within 3″ is not the TIC target (Tmag 19.3 vs 15.4); the planet is not detected anyway.

`checks/gaia_acceleration.py` (output `results/gaia_dr4_acceleration.csv`): a distant companion accelerates the system, and a line-of-sight acceleration a_r makes the period appear to change at dP/dt = P a_r / c. For every planet the script gives the a_r needed to explain the measured dP/dt and the DR4 sky-plane acceleration, if DR4 fits one (4740.47 × acceleration [mas/yr²] / parallax [mas], in m/s/yr).
- **WASP-46:** the only target with an acceleration solution: 49 ± 9 m/s/yr in the sky plane, against 38 ± 3 m/s/yr needed. See [WASP-46 b](#wasp-46-b).
- **No acceleration solution** for WASP-4 (needs 12.5 m/s/yr), WASP-12 (99), WASP-19 (17), TrES-1 (15), TrES-5 (19), XO-4 (40), CoRoT-2 (72). This makes a companion less likely for the larger values, but does not exclude one: the acceleration can lie along the line of sight, which Gaia does not see.
- **Gaia transit detections** (`vari_planetary_transit`) agree with our ephemerides within minutes where Gaia found the true period (KELT-16 +2 min, WASP-104 −1 min, XO-4 −12 min); elsewhere Gaia found an alias of the period and no comparison is made. Gaia times are not used as timing points (sparse sampling, no errors given).

## Tools
Python 3.12 · lightkurve · numpy · scipy · emcee · corner · matplotlib
