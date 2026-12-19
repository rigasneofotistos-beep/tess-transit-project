# Sample selection criteria

Written and committed **before** the selection script was run, so the planets are chosen by rule and not by
looking at names or results.

## Goal

About 30 planets in total. Planets are analysed first and grouped **afterwards**, by planet and star properties
known before the analysis (period, mass, radius, host Teff, ...). Never by timing results (dP/dt, ΔBIC).

## Step 1 — the pool (data-quality criteria only)

A planet enters the pool if all of these hold:

1. **Listed in Ivshina & Winn (2022) table4** (`data/literature/ivshina_winn2022_table4.csv`), matched to the
   NASA Exoplanet Archive `pscomppars` table by host name and by period (the archive planet whose period is
   closest to the period implied by the table4 epochs and times).
2. **Giant planet:** archive radius ≥ 0.5 R_Jup.
3. **Period ≤ 10 d.**
4. **Published times:** ≥ 20 rows in table4 that are not "This work" and whose time system is BJD_TDB,
   "BJD TDB" (same system, different spelling) or BJD_TT (TT − TDB < 2 ms, negligible against errors of
   seconds). HJD and plain "BJD" rows are not counted.
5. **Baseline:** the earliest counted time is before 2016-01-01 (BJD 2457388.5), so that with TESS up to 2026
   the baseline is ≥ 10 years.
6. **TESS:** ≥ 2 SPOC light curves at 120 s cadence (lightkurve search on the host name).
7. **Archive values present:** period and host Teff.

Fallback, decided now: if the pool has fewer than 40 planets, relax criterion 4 to ≥ 15 times; if still
fewer than 40, relax criterion 5 to before 2018-01-01. Any fallback used is reported.

## Step 2 — the sample (stratified, random within strata)

Strata: period × host Teff, 3 × 3 = 9 cells.

- Period [d]: < 1.5 | 1.5–3 | 3–10
- Host Teff [K]: < 5500 | 5500–6250 | ≥ 6250 (6250 K is about the Kraft break)

The 7 planets already analysed (WASP-18 b, WASP-19 b, WASP-12 b, WASP-4 b, WASP-43 b, HAT-P-12 b, TrES-1 b)
stay in the project and count in their cells if they are in the pool. They were chosen from the literature
(mostly earlier claims of period changes), so they are flagged `selected_by = literature`; every comparison
between groups is shown with and without them.

Filling 23 new places, one at a time: take the cell with the fewest planets so far that still has unused pool
planets (ties: the order of the list above, period first), and draw one planet from it at random
(`numpy.random.default_rng(42)`). Stop at 23 or when the pool is used up.

The order of the draw is the order of analysis, in batches of 3.

## Step 3 — check at about 15 planets

Look at how the analysed planets spread over period, mass, radius and host Teff. Gaps may be filled by
re-weighting the draw for the rest, using properties only, never results. Any change is written here with a date.

## Outputs

- `selection/pool.csv`: every table4 system, with the values used and pass/fail for each criterion.
- `selection/sample.csv`: the 30 planets, cell, `selected_by` (literature / draw) and draw order.

## History (added 2026-12-08, no rule changed)

- **WASP-18 b was the pilot.** The pipeline was built and checked on it first (TESS Sectors 2–3, transit shape
  within 0.5σ of Deline et al. 2025). It was chosen because it is bright, has a deep transit and many published
  analyses, not for its timing.
- **The next 6 planets (WASP-19, WASP-4, WASP-12, WASP-43, HAT-P-12, TrES-1) were chosen from the literature**,
  mostly because period changes had been claimed for them.
- **These criteria were written after those 7 analyses**, as the first formal selection rule (no earlier rule
  existed), and committed before the selection script was run.
- **WASP-18 b is outside the pool** because of criterion 4: of its 104 rows in table4, 91 are "This work"
  (Ivshina & Winn's own TESS times) and only 13 are independent published times. The rule counts only
  independent times, because TESS times are measured here and counting theirs too would use the same data twice.
- The threshold of 20 is a round, empirical choice, not derived from a calculation. Since it was written after
  the 7 planets were known, a link between the threshold and WASP-18 b cannot be formally ruled out. WASP-18 b
  therefore stays in the project and in the README, marked as the pilot outside the sample, and every comparison
  is shown with and without the literature-chosen planets.

## Extension to the whole pool (added 2026-12-20, no criterion changed)

- **Decision (the user, 2026-12-20):** after the 23 draws, analyse the 11 pool planets that were left, so the
  sample becomes the **complete pool**: every planet that passes Step 1 (40), plus the pilot WASP-18 b.
- **Why:** a complete sample ("all hot Jupiters that meet these data-quality criteria") is a stronger and more
  useful catalogue than a random subset of it. The decision was taken after the 29 analyses; it uses no result,
  because it adds every remaining pool planet, whatever its data show.
- **Order:** `selection/build_sample.py --all` continues the same rule (cell with the fewest planets first, ties
  by the list order) and the same random stream (`default_rng(42)`) past 23 until the pool is used up. Draws
  1–23 and `pool.csv` are unchanged (checked). Draws 24–34, analysed in this order, 3 per batch:
  HAT-P-8 b, Qatar-1 b, HAT-P-36 b | HAT-P-16 b, WASP-10 b, WASP-41 b | HAT-P-23 b, WASP-48 b, TrES-3 b |
  TrES-2 b, HAT-P-5 b.
- Step 3 (re-weighting at about 15 planets) no longer applies: with the whole pool there is nothing to re-weight.
