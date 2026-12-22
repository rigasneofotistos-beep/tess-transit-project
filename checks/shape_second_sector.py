r"""Run: .venv\Scripts\python.exe checks\shape_second_sector.py [hat-p-20] [wasp-36] [wasp-28] [xo-3] [wasp-46] [wasp-33] [wasp-2] [wasp-1] [kelt-3] [corot-5] [xo-4] [ogle-tr-113] [kelt-16] [xo-2n] [wasp-5] [xo-5] [xo-1] [tres-5] [ogle-tr-56] [wasp-104] [corot-2] [wasp-11] [hat-p-8 ... hat-p-5]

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
from dataclasses import replace
from nbconfig import notebook_config, ROOT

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
    # same values and sources as planets/WASP-28b.ipynb; S70 = the next sector (S42 has a 7.7-d gap)
    "wasp-28": dict(target="WASP-28", planet="WASP-28 b", sector=70, u1=0.2393, u2=0.2987,
                    lit={"Rp/Rs": (0.11402, 0.00118), "a/Rs": (8.79, 0.19), "b": (0.21, 0.10), "i [deg]": (88.61, 0.67)},
                    lit_P=(3.408830, 0.000006), lit_ref="Anderson et al. (2015)", period_range=(1.0, 5.0),
                    nsteps=12000, burn=3000),
    # same values and sources as planets/XO-3b.ipynb; S59 = the next sector
    "xo-3": dict(target="XO-3", planet="XO-3 b", sector=59, u1=0.2196, u2=0.3061,
                 lit={"Rp/Rs": (0.09057, 0.00057), "a/Rs": (7.07, 0.31), "b": (0.705, 0.023), "i [deg]": (84.20, 0.54)},
                 lit_P=(3.1915239, 0.0000068), lit_ref="Winn et al. (2008)", period_range=(1.0, 5.0)),
    # same values and sources as planets/WASP-46b.ipynb; S27 = the next sector
    "wasp-46": dict(target="WASP-46", planet="WASP-46 b", sector=27, u1=0.2990, u2=0.2750,
                    lit={"Rp/Rs": (0.14075, 0.00035), "a/Rs": (5.851, 0.038), "b": (0.733, 0.018), "i [deg]": (82.80, 0.17)},
                    lit_P=(1.43036763, 0.00000093), lit_ref="Ciceri et al. (2016)"),
    # WASP-33 b: S58 is 3 years after S18; nodal precession changes b (expected |b| larger, see planets/WASP-33b.ipynb)
    "wasp-33": dict(target="WASP-33", planet="WASP-33 b", sector=58, u1=0.1666, u2=0.3320,
                    lit={"Rp/Rs": (0.1121, 0.0007), "a/Rs": (3.651, 0.033), "b": (0.132, 0.030), "i [deg]": (87.93, 0.47)},
                    lit_P=(1.2198635, 0.0000068), lit_ref="Kalman et al. (2022)",
                    # default 4000 steps gave chain/tau = 42 (< 50); longer chain, nothing else changed
                    nsteps=12000, burn=3000),
    "wasp-2": dict(target="WASP-2", planet="WASP-2 b", sector=81, u1=0.3990, u2=0.2216,
                   lit={"Rp/Rs": (0.1328, 0.0007), "a/Rs": (8.084, 0.118), "b": (0.731, 0.026), "i [deg]": (84.81, 0.17)},
                   lit_P=(2.15222144, 0.00000039), lit_ref="Southworth et al. (2010)"),
    "wasp-1": dict(target="WASP-1", planet="WASP-1 b", sector=84, u1=0.2520, u2=0.3030,
                   lit={"Rp/Rs": (0.10362, 0.00075), "a/Rs": (5.687, 0.048), "b": (0.00, 0.12), "i [deg]": (90.0, 1.3)},
                   lit_P=(2.5199454, 0.0000005), lit_ref="Maciejewski et al. (2014)",
                   # default 4000 steps gave chain/tau = 49 (< 50), as in S57 (b near 0); longer chain
                   nsteps=12000, burn=3000),
}
# From batch 4 on: the Config is read from the planet notebook and only the sector is changed (no copied values)
SECOND = {  # slug: (notebook, second sector, reason)
    "kelt-3": ("planets/KELT-3b.ipynb", 48, "the only other 120-s sector"),
    "corot-5": ("planets/CoRoT-5b.ipynb", 33, "the next sector"),
    "xo-4": ("planets/XO-4b.ipynb", 47, "the next sector"),
    "ogle-tr-113": ("planets/OGLE-TR-113b.ipynb", 64, "the next sector"),
    "kelt-16": ("planets/KELT-16b.ipynb", 41, "the next sector"),
    "xo-2n": ("planets/XO-2Nb.ipynb", 47, "the next sector"),
    "wasp-5": ("planets/WASP-5b.ipynb", 29, "the next sector"),
    "xo-5": ("planets/XO-5b.ipynb", 60, "the next sector"),
    "xo-1": ("planets/XO-1b.ipynb", 51, "the next sector"),
    "tres-5": ("planets/TrES-5b.ipynb", 55, "the next sector"),
    "ogle-tr-56": ("planets/OGLE-TR-56b.ipynb", 91, "the next sector"),
    "wasp-104": ("planets/WASP-104b.ipynb", 46, "the next sector"),
    "corot-2": ("planets/CoRoT-2b.ipynb", 81, "the next sector"),
    "wasp-11": ("planets/WASP-11b.ipynb", 58, "the next sector"),
    "hat-p-8": ("planets/HAT-P-8b.ipynb", 83, "the only other 120-s sector"),
    "qatar-1": ("planets/Qatar-1b.ipynb", 21, "the next sector"),
    "hat-p-36": ("planets/HAT-P-36b.ipynb", 49, "the next sector"),
    "hat-p-16": ("planets/HAT-P-16b.ipynb", 57, "the next sector"),
    "wasp-10": ("planets/WASP-10b.ipynb", 83, "the only other 120-s sector"),
    "wasp-41": ("planets/WASP-41b.ipynb", 37, "the next sector"),
    "hat-p-23": ("planets/HAT-P-23b.ipynb", 55, "the next sector"),
    "wasp-48": ("planets/WASP-48b.ipynb", 26, "the next sector"),
    "tres-3": ("planets/TrES-3b.ipynb", 26, "the next sector"),
    "tres-2": ("planets/TrES-2b.ipynb", 40, "the next sector"),
    "hat-p-5": ("planets/HAT-P-5b.ipynb", 40, "the next sector"),
}
for slug, (nb, sec, why) in SECOND.items():
    CONFIGS[slug] = replace(notebook_config(ROOT / nb), sector=sec)

only = sys.argv[1:]
for slug, kw in CONFIGS.items():
    if only and slug not in only:
        continue
    cfg = kw if isinstance(kw, tp.Config) else tp.Config(**kw)
    print(f"\n==================== {slug} sector {cfg.sector}")
    run = tp.Run(cfg)
    run.stage1_data(); run.stage2_bls(); run.stage3_select(); run.stage4_first_fit()
    run.stage5_ephemeris(); run.stage6_mcmc(); run.stage7_results()
