# TESS transit project — standing instructions

## Goal
Build a public portfolio of TESS exoplanet analyses that shows space-sector people what I can do.
Aim: volume with speed. The complete pool: the 7 analysed first (chosen from the literature) + all 34 drawn by
rule (23 drawn first, then the 11 left in the pool, decided 2026-12-20; selection/CRITERIA.md,
selection/sample.csv; analyse in draw order, 3 per batch). 41 planets in all (WASP-18 b is the pilot, outside the pool). Planets are grouped
afterwards by planet/star properties, never by timing results. The series should end as a homogeneous
catalogue of TESS transit times (2019–2026), frozen as v1.0 in the GitHub repo.
- Purpose (decided 2026-12-23): show my work to possible employers, not publish science. No Zenodo DOI, no
  Research Note, no LICENSE needed (optional, my choice). Spend effort on what an employer sees: the README
  as a landing page (what I did, tools, 2-3 key figures), clean code, the January posts. Scientific rigour
  stays exactly as strict.
- After each batch of 3: tell me what was made, write the teaching doc per planet, and extend the physics &
  maths study doc (https://claude.ai/artifact/FkxLYDMPGnCd9r2rd2bBm3) with any new concept. The study doc is
  for my own learning, not the portfolio. From 2026-12-20: that doc stays as it is; new concepts go to a list
  for the new course (https://claude.ai/artifact/7n8WnXLS1jQTT1VjKDDdHW). Teaching docs for batches 9-12 are
  short (summary + 3 scientist questions).

## How we work
- You write and run the code. I run, read and question it. I don't need to write code from memory.
- I aim for high-level understanding: what each stage does, why, which decision matters, how to check it,
  and which Python tool is used. I must be able to defend every stage to a scientist.
- After each planet, give me a short summary: results, deviations from literature, and 3 questions
  a scientist would ask me, with short answers.
- Only insist on code details in these areas: phase/modulo formula, boolean selection and array sync,
  transit_model parameters, curve_fit sigma/absolute_sigma, reduced chi2, log_prob (priors/likelihood),
  Jupyter kernel state.
- Explanations to me in Greek; code, comments, plot labels, README in English.

## Scientific rules
- Never copy choices from one planet to another without checking (window, mask, limb darkening, exclusions).
- Never remove data without an independent reason (quality flag, known event). Report outliers, don't drop them.
- Separate clearly: established / likely / hypothesis.
- Be strict. Agreement with literature is a check, not proof. Report disagreements, don't tune them away.
- Seeds fixed. Results: one file per sector, results/<planet>_s<sector>[_variant].json
  (e.g. wasp-19_s36.json, wasp-19_s9_sap.json). Transit times to CSV.

## Project rules
- Don't edit 01_first_lightcurve.ipynb or 02_WASP19b_lightcurve.ipynb (reference notebooks).
- Python: .venv\Scripts\python.exe (Python 3.12.10). Project is in OneDrive (venv inside, accepted).
- Commit after every finished step, with a clear message.
- Teaching doc (cards per stage): https://claude.ai/artifact/4gbDdT539j82MbY9akN9ej
