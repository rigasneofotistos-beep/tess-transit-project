r"""Run: .venv\Scripts\python.exe checks\injection_summary.py

Summary of checks/injection_recovery.py next to the red-noise beta of checks/red_noise_beta.py.
Per planet: scatter (std) of transit-time pulls and of the shape pulls; pooled over planets per parameter.
A std of 1 means the quoted errors are right; 1.5 means they are 1.5 times too small.
The error of a std from n pulls is about std / sqrt(2(n - 1)).
Output: results/injection_recovery/summary.csv, figures/checks/injection_recovery.png
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
D = ROOT / "results/injection_recovery"
beta = pd.read_csv(ROOT / "results/red_noise_beta.csv").set_index("planet")

rows = []
for f in sorted(D.glob("*_times.csv")):
    slug = f.name[:-len("_times.csv")]
    t = pd.read_csv(f)
    s = pd.read_csv(D / f"{slug}_shape.csv")
    row = {"planet": slug, "n_times": len(t), "time_pull_mean": t.pull.mean(), "time_pull_std": t.pull.std(ddof=1),
           "beta_median": beta.loc[slug, "beta_median"], "beta_20min": beta.loc[slug, "beta_20min"]}
    for p in ["Rp/Rs", "a/Rs", "b", "P_d", "T0"]:
        row[f"{p}_pull_rms"] = np.sqrt(np.mean(s[s.param == p].pull ** 2))
    rows.append(row)
S = pd.DataFrame(rows)
S.to_csv(D / "summary.csv", index=False, float_format="%.3f")
pd.set_option("display.width", 200)
print(S.round(2).to_string(index=False))

print("\nPooled over planets (shape: 4 injections each):")
allshape = pd.concat([pd.read_csv(f).assign(planet=f.name[:-10]) for f in sorted(D.glob("*_shape.csv"))])
for p, g in allshape.groupby("param"):
    print(f"  {p:6s} n={len(g):3d}  mean pull {g.pull.mean():+.2f}  std {g.pull.std(ddof=1):.2f}")
allt = pd.concat([pd.read_csv(f) for f in sorted(D.glob("*_times.csv"))])
print(f"  times  n={len(allt):3d}  mean pull {allt.pull.mean():+.2f}  std {allt.pull.std(ddof=1):.2f}")
r = np.corrcoef(S.beta_median, S.time_pull_std)[0, 1]
print(f"\nCorrelation of time-pull std with beta: r = {r:.2f}")

fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.2))
err = S.time_pull_std / np.sqrt(2 * (S.n_times - 1))
a1.errorbar(S.beta_median, S.time_pull_std, err, fmt="o", color="k")
for _, q in S.iterrows():
    a1.annotate(q.planet, (q.beta_median, q.time_pull_std), fontsize=7, xytext=(3, 3), textcoords="offset points")
m = max(S.beta_median.max(), S.time_pull_std.max()) + 0.2
a1.plot([1, m], [1, m], "r--", lw=1, label="std = beta")
a1.axhline(1, color="0.6", lw=0.8)
a1.set_xlabel(r"Red-noise $\beta$ (residuals, 10–30 min)"); a1.set_ylabel("Std of transit-time pulls")
a1.legend(fontsize=8); a1.set_title("Are the transit-time errors right?")
z = np.linspace(-5, 5, 200)
a2.hist(np.clip(allt.pull, -6, 6), bins=40, density=True, color="0.7", label="transit times")
a2.plot(z, np.exp(-z ** 2 / 2) / np.sqrt(2 * np.pi), "r", label="N(0, 1)")
a2.set_xlabel("Pull = (recovered − true) / error"); a2.legend(fontsize=8); a2.set_title("All injected transits")
plt.tight_layout()
(ROOT / "figures/checks").mkdir(parents=True, exist_ok=True)
plt.savefig(ROOT / "figures/checks/injection_recovery.png", dpi=150, bbox_inches="tight")
print("Saved figures/checks/injection_recovery.png")
