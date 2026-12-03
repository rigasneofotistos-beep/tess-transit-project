r"""Run: .venv\Scripts\python.exe checks\wasp12_window_test.py

WASP-12 b: how do the fit window and the detrending window change the residual curvature and the transit shape?"""
import sys, warnings
warnings.filterwarnings("ignore")
import matplotlib; matplotlib.use("Agg")
import numpy as np
from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # project root
import tess_pipeline as tp

base = dict(target="WASP-12", planet="WASP-12 b", sector=20, u1=0.24, u2=0.31,
            lit={"Rp/Rs": (0.11600, 0.00045), "a/Rs": (3.061, 0.034), "b": (0.344, 0.036), "i [deg]": (83.54, 0.74)},
            lit_P=(1.09141685, 0.00000025), lit_ref="Wong et al. (2022)", variant="test")
T = tp.Run(tp.Config(**base)).T14_lit
print(f"T14 = {T:.4f} d, P = 1.0914 d")

def curvature(run):
    """Fit a + c*ph^2 to the out-of-transit binned residuals; return c*edge^2 [ppm] and its significance."""
    xb, yb, eb = tp.bin_phase(run.x, run.y, run.yerr, run.cfg.bin_min, run.window)
    dt0, k, a, b, f0 = run.p4
    res = yb - f0 * run.model(xb - dt0, k, a, b, run.P_bls)
    oot = np.abs(xb - dt0) > T / 2
    A = np.vstack([np.ones(oot.sum()), (xb[oot] - dt0) ** 2]).T
    W = 1 / eb[oot] ** 2
    cov = np.linalg.inv(A.T @ (A * W[:, None]))
    coef = cov @ (A.T @ (W * res[oot]))
    edge = run.window ** 2
    return coef[1] * edge * 1e6, coef[1] / np.sqrt(cov[1, 1])

rows = []
for wl in [901, 541, 361]:                       # detrending window: 30 h, 18 h, 12 h
    for fac in [1.0, 1.5, 2.5]:                  # fit window half-width = fac x T14
        cfg = tp.Config(**base, window=fac * T, window_length=wl)
        run = tp.Run(cfg)
        import contextlib, io
        with contextlib.redirect_stdout(io.StringIO()):
            run.stage1_data(plot=False); run.stage2_bls(plot=False); run.stage3_select(plot=False)
            run.stage4_first_fit(plot=False)
        amp, sig = curvature(run)
        dt0, k, a, b, f0 = run.p4
        rows.append((wl, fac, run.window, k, a, b, amp, sig))
        print(f"detrend {wl * 2 / 60:4.0f} h | window +/-{fac:.1f} T14 ({run.window:.3f} d) | "
              f"k {k:.5f} a/Rs {a:.3f} b {b:.3f} | residual curvature at edge {amp:+5.0f} ppm ({sig:+.1f} sigma)")
