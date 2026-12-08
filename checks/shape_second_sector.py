r"""Run: .venv\Scripts\python.exe checks\shape_second_sector.py [hat-p-20] [wasp-36]

Transit shape (Stages 1-7) in a second, independent sector, to tell a sector-specific problem from a real
disagreement with the literature. Same Config as the planet notebook except the sector. Not tuned: the result
is reported whatever it is. Results: results/<planet>_s<sector>.json, figures under figures/<planet>/s<sector>/.
"""
import sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import tess_pipeline as tp

LIT = "data/literature/ivshina_winn2022_table4.csv"
CONFIGS = {
    # same values and sources as planets/HAT-P-20b.ipynb; S71 = first sector of the second TESS visit
    "hat-p-20": dict(target="HAT-P-20", planet="HAT-P-20 b", sector=71, u1=0.5105, u2=0.1574,
                     lit={"Rp/Rs": (0.1284, 0.0016), "a/Rs": (11.17, 0.29), "b": (0.631, 0.028), "i [deg]": (86.8, 0.2)},
                     lit_P=(2.875317, 0.000004), lit_ref="Bakos et al. (2011)", period_range=(1.0, 5.0)),
    # same values and sources as planets/WASP-36b.ipynb; S61 = a later sector with full coverage
    "wasp-36": dict(target="WASP-36", planet="WASP-36 b", sector=61, u1=0.2610, u2=0.2915,
                    lit={"Rp/Rs": (0.13842, 0.00072), "a/Rs": (5.977, 0.082), "b": (0.665, 0.013), "i [deg]": (83.61, 0.21)},
                    lit_P=(1.5373653, 0.0000026), lit_ref="Smith et al. (2012)"),
}
only = sys.argv[1:]
for slug, kw in CONFIGS.items():
    if only and slug not in only:
        continue
    print(f"\n==================== {slug} sector {kw['sector']}")
    run = tp.Run(tp.Config(**kw))
    run.stage1_data(); run.stage2_bls(); run.stage3_select(); run.stage4_first_fit()
    run.stage5_ephemeris(); run.stage6_mcmc(); run.stage7_results()
