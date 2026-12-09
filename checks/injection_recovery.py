r"""Run: .venv\Scripts\python.exe checks\injection_recovery.py [slug ...]

Injection-recovery test of the pipeline on real TESS noise (the "synthetic data" branch of the workflow).
For each planet notebook (main sector, same Config):
  1. the real transits are divided out with the saved MCMC model (results/<planet>_s<sector>.json);
  2. a planet with exactly that shape (k, a/Rs, b, P) is injected at a different phase (OFFSETS x P), where
     the noise is real but the true parameters and mid-times are known;
  3. Stages 1-6 run unchanged; recovered values are compared with the truth.
Pull = (recovered - true) / quoted error. If the quoted errors are right, pulls scatter with standard
deviation 1. A larger scatter means the errors are too small (by that factor).
Offsets avoid the real transit and the secondary eclipse (phase 0.5). Offsets 0.22/0.28 (and 0.72/0.78)
share part of their noise, so the four injections per planet are not fully independent.
Output: results/injection_recovery/<planet>_shape.csv and <planet>_times.csv
"""
import sys, io, json, contextlib
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import tess_pipeline as tp
from nbconfig import all_planet_configs, ROOT

OFFSETS = (0.22, 0.28, 0.72, 0.78)
OUT = ROOT / "results/injection_recovery"
OUT.mkdir(parents=True, exist_ok=True)


class InjRun(tp.Run):
    """Run whose downloaded light curve has the real transits divided out and a known planet injected."""
    def __init__(self, cfg, real, T0_fake):
        super().__init__(cfg)
        self.real, self.T0_fake = real, T0_fake

    def _download(self, sector):
        lc = super()._download(sector)
        k, a, b, P, T0 = (self.real[x] for x in ("k", "a", "b", "P", "T0"))
        t = tp.arr(lc.time)
        m = lambda T: tp.transit_model(tp.phase(t, T, P), k, a, b, P, self.cfg.u1, self.cfg.u2)
        fac = m(self.T0_fake) / m(T0)
        lc = lc.copy()
        lc.flux = lc.flux * fac
        lc.flux_err = lc.flux_err * fac
        return lc


only = sys.argv[1:]
for slug, cfg in all_planet_configs().items():
    if only and slug not in only:
        continue
    r = json.loads((ROOT / f"results/{slug}_s{cfg.sector}.json").read_text())
    real = {"k": r["Rp/Rs"][0], "a": r["a/Rs"][0], "b": r["b"][0], "P": r["P_d"][0], "T0": r["T0_btjd"][0]}
    shape_rows, time_rows = [], []
    for off in OFFSETS:
        T0f = real["T0"] + off * real["P"]
        run = InjRun(cfg, real, T0f)
        with contextlib.redirect_stdout(io.StringIO()):
            run.stage1_data(plot=False); run.stage2_bls(plot=False); run.stage3_select(plot=False)
            run.stage4_first_fit(plot=False); run.stage5_ephemeris(plot=False); run.stage6_mcmc(plot=False)
        truth = {"Rp/Rs": real["k"], "a/Rs": real["a"], "b": real["b"], "P_d": real["P"]}
        Tt = T0f + real["P"] * np.round((run.T0_new - T0f) / real["P"])
        rec = {nm: run.post[nm] for nm in ("Rp/Rs", "a/Rs", "b")}
        rec["P_d"] = (run.P_new, run.P_err)
        rec["T0"] = (run.T0_new, run.T0_err); truth["T0"] = Tt
        for nm, (v, e) in rec.items():
            shape_rows.append((off, nm, truth[nm], v, e, (v - truth[nm]) / e))
        E, T, Te = run.tt5[:, 0], run.tt5[:, 1], run.tt5[:, 2]
        Ttrue = T0f + real["P"] * np.round((T - T0f) / real["P"])
        for ep, tr, tm, te in zip(E, Ttrue, T, Te):
            time_rows.append((off, int(ep), tr, tm, te, (tm - tr) / te))
        z = (T - Ttrue) / Te
        print(f"{slug:9s} offset {off:.2f} | chain/tau {run.tau_ratio:4.0f} | "
              + " ".join(f"{nm} {(v - truth[nm]) / e:+.2f}" for nm, (v, e) in rec.items())
              + f" | {len(z)} times: pull mean {z.mean():+.2f} std {z.std(ddof=1):.2f}", flush=True)
    with open(OUT / f"{slug}_shape.csv", "w") as fh:
        fh.write("offset,param,true,recovered,error,pull\n")
        for row in shape_rows:
            fh.write(f"{row[0]},{row[1]},{row[2]:.8f},{row[3]:.8f},{row[4]:.8f},{row[5]:.3f}\n")
    with open(OUT / f"{slug}_times.csv", "w") as fh:
        fh.write("offset,epoch,t_true_btjd,t_rec_btjd,err_d,pull\n")
        for row in time_rows:
            fh.write(f"{row[0]},{row[1]},{row[2]:.6f},{row[3]:.6f},{row[4]:.6f},{row[5]:.3f}\n")
