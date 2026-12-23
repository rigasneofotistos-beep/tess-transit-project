"""TESS transit pipeline: one planet, one main sector, plus multi-sector transit timing.

Usage (from a per-planet notebook):

    import tess_pipeline as tp
    cfg = tp.Config(target="WASP-19", planet="WASP-19 b", sector=36, ...)
    run = tp.Run(cfg)
    run.stage1_data(); run.stage2_bls(); ...; run.stage8_timing()

Each stage stores its results on the Run object, so later stages never depend on
hidden notebook variables. Stages must be run in order; each checks that the
previous one has been run.

Same logic as 03_WASP19b_pipeline.ipynb. Choices that depend on the planet
(windows, timing ranges, BLS durations) are in Config and are derived from the
literature transit duration when not given, so they are never silently copied
from one planet to another.
"""
from __future__ import annotations

import json
import time
from dataclasses import dataclass, field, asdict
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

ROOT = Path(__file__).resolve().parent


# --------------------------------------------------------------------------- helpers
def arr(q):
    """Quantity / Time / masked array -> plain float NumPy array."""
    v = getattr(q, "value", q)
    v = getattr(v, "unmasked", v)
    return np.asarray(v, dtype=float)


def phase(t, T0, P):
    """Time from the nearest mid-transit, in days (between -P/2 and +P/2)."""
    return (t - T0 + P / 2) % P - P / 2


def t14(P, k, a, b):
    """Total transit duration [d] for a circular orbit."""
    inc = np.arccos(b / a)
    return P / np.pi * np.arcsin(np.sqrt((1 + k) ** 2 - b ** 2) / (a * np.sin(inc)))


NR = 100
FRAC = (np.arange(NR) + 0.5) / NR


def transit_model(ph, k, a, b, P, u1, u2):
    """Relative flux vs time from mid-transit ph [d]. Circular orbit, quadratic limb darkening.

    k = Rp/Rs, a = a/Rs, b = impact parameter, P = period [d], u1, u2 = limb darkening.
    The blocked light is integrated over NR thin rings of the stellar disc.
    """
    ph = np.atleast_1d(np.asarray(ph, dtype=float))
    phi = 2 * np.pi * ph / P                                     # orbital phase angle
    z = np.sqrt((a * np.sin(phi)) ** 2 + (b * np.cos(phi)) ** 2)  # star-planet distance [Rs]
    flux = np.ones_like(ph)
    on = (z < 1 + k) & (np.cos(phi) > 0)                         # in front of the star
    if not on.any():
        return flux
    zz = np.maximum(z[on], 1e-9)
    lo = np.clip(zz - k, 0, 1)
    hi = np.clip(zz + k, 0, 1)
    r = lo[:, None] + FRAC[None, :] * (hi - lo)[:, None]         # ring radii on the star
    dr = (hi - lo)[:, None] / NR
    c = (r ** 2 + zz[:, None] ** 2 - k ** 2) / (2 * r * zz[:, None])
    arc = 2 * r * np.arccos(np.clip(c, -1, 1))                   # ring length behind the planet
    mu = np.sqrt(np.clip(1 - r ** 2, 0, None))
    I = 1 - u1 * (1 - mu) - u2 * (1 - mu) ** 2                   # limb-darkened brightness
    F0 = np.pi * (1 - u1 / 3 - u2 / 6)                           # total stellar flux
    flux[on] = 1 - np.sum(I * arc * dr, axis=1) / F0
    return flux


def bin_phase(ph, fl, er, width_min, lim):
    """Weighted (1/sigma^2) phase bins; bins with < 3 points are dropped."""
    edges = np.arange(-lim, lim + 1e-9, width_min / 1440)
    idx = np.digitize(ph, edges) - 1
    xb, yb, eb = [], [], []
    for j in range(len(edges) - 1):
        s = idx == j
        if s.sum() >= 3:
            w = 1 / er[s] ** 2
            xb.append(np.sum(w * ph[s]) / w.sum())
            yb.append(np.sum(w * fl[s]) / w.sum())
            eb.append(1 / np.sqrt(w.sum()))
    return np.array(xb), np.array(yb), np.array(eb)


def red_noise_beta(t, res, cadence_s, bins_min=(10, 15, 20, 30)):
    """Time-averaging red-noise factor beta (Winn et al. 2008) of unbinned residuals.

    Residuals are cut into stretches without gaps (> 2 cadences); inside each stretch consecutive points are
    averaged in non-overlapping bins of n points. For white noise the scatter of the bin means is
    sigma_1 / sqrt(n) * sqrt(M / (M - 1)) (M = number of bins); beta = measured / expected.
    bins_min: bin widths [min]; 10-30 min is the ingress/egress time scale that sets the timing errors.
    Returns ({bin_min: beta}, median beta). beta = 1 means white noise; beta > 1 means errors from white-noise
    statistics are too small by about that factor.
    """
    o = np.argsort(t)
    t, res = t[o], res[o]
    cuts = np.where(np.diff(t) > 2 * cadence_s / 86400)[0] + 1
    chunks = np.split(res, cuts)
    s1 = np.std(res)
    out = {}
    for bm in bins_min:
        n = int(round(bm * 60 / cadence_s))
        means = [ch[i:i + n].mean() for ch in chunks for i in range(0, len(ch) - n + 1, n)]
        M = len(means)
        if n < 2 or M < 10:
            continue                                           # too few bins for a meaningful scatter
        out[bm] = float(np.std(means) / (s1 / np.sqrt(n) * np.sqrt(M / (M - 1))))
    return out, (float(np.median(list(out.values()))) if out else float("nan"))


def transit_times(t, f, e, T0, P, k, a, b, f0, u1, u2, half, need, cadence_s,
                  scan=0.01, step=0.00002):
    """Mid-time of every fully covered transit: chi2 scan of a fixed shape + parabola at the minimum.

    half: data kept either side of each predicted mid-time [d]
    need: data must reach at least this far either side of mid-time [d] (complete transit)
    scan: search +/- this far around the prediction [d]. Above 0.01 d a coarse pass (step 0.0005 d) finds the
          minimum first, then the usual fine +/-0.01 d scan runs around it.
    Returns array of (epoch, t_mid, error) with error from delta-chi2 = 1, inflated if chi2_r > 1.
    """
    def chi2(ts, fs, es, tc, shifts):
        return np.array([np.sum(((fs - f0 * transit_model(ts - tc - d, k, a, b, P, u1, u2)) / es) ** 2)
                         for d in shifts])

    fine = np.arange(-0.01, 0.01, step)
    out = []
    for ep in range(int(np.floor((t.min() - T0) / P)), int(np.ceil((t.max() - T0) / P)) + 1):
        tc = T0 + ep * P
        s = np.abs(t - tc) < half
        ts, fs, es = t[s], f[s], e[s]
        if len(ts) < 0.7 * (2 * half * 1440 / (cadence_s / 60)) or ts.min() > tc - need or ts.max() < tc + need:
            continue                                           # incomplete transit
        if scan > 0.01:
            coarse = np.arange(-scan, scan, 0.0005)
            shifts = coarse[np.argmin(chi2(ts, fs, es, tc, coarse))] + fine
        else:
            shifts = np.arange(-scan, scan, step)
        chi = chi2(ts, fs, es, tc, shifts)
        j = np.argmin(chi)
        if j < 3 or j > len(shifts) - 4:
            continue                                           # minimum at the edge: unreliable
        c2, c1, c0 = np.polyfit(shifts[j - 3:j + 4], chi[j - 3:j + 4], 2)
        if c2 <= 0:
            continue                                           # chi2 not convex at the minimum: no error defined
                                                               # (found by checks/injection_recovery.py, WASP-1)
        dbest = -c1 / (2 * c2)
        chi_r = chi[j] / (len(ts) - 1)
        out.append((ep, tc + dbest, np.sqrt(max(chi_r, 1) / c2)))
    return np.array(out).reshape(-1, 3)


TIME_SYSTEMS_OK = ("BJD_TDB", "BJD TDB", "BJD_TT")


def load_literature_times(path, system):
    """Published mid-transit times from an Ivshina & Winn (2022) table4-style CSV.

    Keeps the time systems the selection rule counts (selection/CRITERIA.md, criterion 4): BJD_TDB, "BJD TDB"
    (same system, other spelling) and BJD_TT (TT - TDB < 2 ms, negligible against errors of seconds). Until v1.0
    only "BJD_TDB" was kept, so 46 valid rows were dropped (fixed for the v1.0 freeze). HJD and plain "BJD"
    rows are not used. Rows marked "This work" (their own TESS times: we measure TESS ourselves) are dropped.
    Returns (t_mid in BTJD = BJD_TDB - 2457000, error [d], reference) arrays.
    """
    import pandas as pd
    df = pd.read_csv(ROOT / path)
    s = df[df["System"] == system]
    if s.empty:
        raise ValueError(f"No rows for system {system!r} in {path}")
    ref = s["Reference"].astype(str).str.strip()
    own_tess = ref == "This work"
    tdb = s["Time System"].isin(TIME_SYSTEMS_OK)
    print(f"Literature times for {system}: {len(s)} rows | dropped {own_tess.sum()} 'This work' (TESS) | "
          f"dropped {np.sum(~tdb & ~own_tess)} not in BJD_TDB/BJD_TT")
    s = s[~own_tess & tdb]
    return (s["T_mid"].to_numpy(float) - 2457000.0, s["Uncertainty (days)"].to_numpy(float),
            s["Reference"].astype(str).to_numpy())


def fit_period_change(E, T, Te, label):
    """Weighted linear and quadratic ephemerides; dP/dt in ms/yr; BIC comparison."""
    n = len(E)
    c1, cv1 = np.polyfit(E, T, 1, w=1 / Te, cov="unscaled")
    c2, cv2 = np.polyfit(E, T, 2, w=1 / Te, cov="unscaled")
    chi_lin = np.sum(((T - np.polyval(c1, E)) / Te) ** 2)
    chi_quad = np.sum(((T - np.polyval(c2, E)) / Te) ** 2)
    dBIC = (chi_lin + 2 * np.log(n)) - (chi_quad + 3 * np.log(n))
    dPdE, dPdE_err = 2 * c2[0], 2 * np.sqrt(cv2[0, 0])
    k = 365.25 * 86400 * 1000 / c1[0]            # d/epoch -> ms/yr
    ms, ms_err = dPdE * k, abs(dPdE_err * k)
    print(f"[{label}] {n} transits over {(T.max() - T.min()) / 365.25:.1f} yr")
    print(f"  Linear:    P = {c1[0]:.8f} +/- {np.sqrt(cv1[0, 0]):.8f} d | reduced chi2 = {chi_lin / (n - 2):.2f}")
    print(f"  Quadratic: dP/dE = {dPdE:.2e} +/- {dPdE_err:.2e} d/epoch -> dP/dt = {ms:.1f} +/- {ms_err:.1f} ms/yr"
          f" ({abs(ms) / ms_err:.1f} sigma from zero) | reduced chi2 = {chi_quad / (n - 3):.2f}")
    print(f"  Delta BIC (linear - quadratic) = {dBIC:.1f}   (> 10 would be strong evidence for a changing period)")
    return {"n": int(n), "baseline_yr": float((T.max() - T.min()) / 365.25),
            "P_lin_d": [float(c1[0]), float(np.sqrt(cv1[0, 0]))], "dPdt_ms_yr": [float(ms), float(ms_err)],
            "dBIC": float(dBIC), "chi2r_lin": float(chi_lin / (n - 2)), "chi2r_quad": float(chi_quad / (n - 3)),
            "c_lin": c1, "c_quad": c2}


# --------------------------------------------------------------------------- config
@dataclass
class Config:
    # ---- target ----
    target: str                     # name MAST understands, e.g. "WASP-19"
    planet: str                     # label for plots, e.g. "WASP-19 b"
    sector: int                     # main sector for stages 1-7
    u1: float                       # quadratic limb darkening, fixed (give the source in the notebook)
    u2: float
    lit: dict                       # {"Rp/Rs": (v, err), "a/Rs": ..., "b": ..., "i [deg]": ...}
    lit_P: tuple                    # (P, err) [d]
    lit_ref: str
    tic: int | None = None          # TIC ID; required when MAST returns more than one SPOC target for the name
    exptime: int = 120              # cadence [s]
    flux_column: str = "pdcsap_flux"

    # ---- analysis choices (None = derived from the literature T14, printed in stage 1) ----
    window_length: int = 901        # detrending window in points (901 x 2 min ~ 30 h)
    period_range: tuple = (0.5, 3.0)
    n_periods: int = 10000
    bls_durations: tuple | None = None   # trial durations [d]; default: 10 values from 0.4 to 1.6 x T14
    window: float | None = None     # half-width kept for fitting [d]; default: 1.5 x T14 (one T14 of baseline each side).
                                    # Wider windows let the phase curve leak in: WASP-12 b at 2.5 x T14 left a
                                    # +535 ppm (6.6 sigma) residual curvature, at 1.5 x T14 none (checks/wasp12_window_test.py)
    mask_factor: float = 1.5        # transit mask = mask_factor x T14
    bin_min: float = 2              # phase-bin width for fitting / MCMC [min]
    fit_max_nfev: int | None = None  # least-squares evaluation limit (stages 4 and 6); None = scipy default
    timing_half: float | None = None   # default: T14/2 + T14
    timing_need: float | None = None   # default: T14/2 + 0.025 d (ingress/egress plus a little baseline)
    timing_sectors: list | None = None  # None = all SPOC sectors at this cadence
    literature_times: str | None = None  # CSV in Ivshina & Winn (2022) table4 format, path relative to project root
    literature_system: str | None = None  # name in that file, e.g. "WASP-012"

    # ---- fit limits (flat priors) ----
    bounds_k: tuple = (0.01, 0.30)
    bounds_a: tuple = (1.5, 30.0)
    bounds_f0: tuple = (0.99, 1.01)

    # ---- MCMC ----
    nwalkers: int = 32
    nsteps: int = 4000
    burn: int = 1000
    seed: int = 42

    # ---- output ----
    variant: str = ""               # suffix for results file names, e.g. "sap"

    @property
    def slug(self):
        return self.target.lower().replace(" ", "")

    @property
    def figdir(self):
        d = ROOT / "figures" / self.slug / (f"s{self.sector}" + (f"_{self.variant}" if self.variant else ""))
        d.mkdir(parents=True, exist_ok=True)
        return d

    @property
    def resdir(self):
        d = ROOT / "results"
        d.mkdir(exist_ok=True)
        return d


# --------------------------------------------------------------------------- pipeline
class Run:
    def __init__(self, cfg: Config):
        self.cfg = cfg
        self.done = set()
        c = cfg
        k, a, b = c.lit["Rp/Rs"][0], c.lit["a/Rs"][0], c.lit["b"][0]
        self.T14_lit = t14(c.lit_P[0], k, a, b)
        T = self.T14_lit
        self.window = c.window if c.window is not None else 1.5 * T
        self.timing_half = c.timing_half if c.timing_half is not None else T / 2 + T
        self.timing_need = c.timing_need if c.timing_need is not None else T / 2 + 0.025
        self.bls_durations = (np.asarray(c.bls_durations) if c.bls_durations is not None
                              else np.linspace(0.4 * T, 1.6 * T, 10))
        self.mask = round(c.mask_factor * T, 3)

    # ---- small utilities ----
    def _need(self, stage):
        if stage not in self.done:
            raise RuntimeError(f"Run {stage} first.")

    def _save(self, name):
        plt.savefig(self.cfg.figdir / f"{name}.png", dpi=150, bbox_inches="tight")

    def _download(self, sector):
        import lightkurve as lk
        c = self.cfg
        for attempt in range(3):                                  # MAST connections sometimes drop
            try:
                sr = self._select_target(lk.search_lightcurve(c.target, mission="TESS", author="SPOC",
                                                              sector=sector, exptime=c.exptime))
                return sr.download(flux_column=c.flux_column)
            except Exception as err:
                if attempt == 2:
                    raise
                print(f"Sector {sector}: download attempt {attempt + 1} failed ({err}); retrying")
                time.sleep(5)

    def _select_target(self, sr):
        """Keep only the SPOC light curve of the intended star. A name search can return several TIC
        entries at the same position (found on OGLE-TR-56: TIC 1425441230, Tmag 18.7, and TIC 1425441246,
        Tmag 15.4, both in Sector 39), and download() silently takes the first. Refuse to guess."""
        names = sorted(set(str(t) for t in sr.target_name))
        if self.cfg.tic is not None:
            sr = sr[sr.target_name == str(self.cfg.tic)]
            if len(sr) == 0:
                raise RuntimeError(f"TIC {self.cfg.tic} not among the search results {names}")
        elif len(names) > 1:
            raise RuntimeError(f"Several TIC targets for '{self.cfg.target}': {names}. Set Config(tic=...).")
        return sr

    def _flatten(self, lc, T0, P, width):
        if width is None:
            return lc.flatten(window_length=self.cfg.window_length)
        m = np.abs(phase(arr(lc.time), T0, P)) < width / 2
        return lc.flatten(window_length=self.cfg.window_length, mask=m)

    def model(self, ph, k, a, b, P):
        return transit_model(ph, k, a, b, P, self.cfg.u1, self.cfg.u2)

    # ---- Stage 1 ----
    def stage1_data(self, plot=True):
        """Download the SPOC light curve (by sector and cadence), remove NaNs, normalise, report gaps."""
        c = self.cfg
        print(f"Literature T14 = {self.T14_lit:.4f} d = {self.T14_lit * 24:.2f} h -> derived choices:")
        print(f"  fit window +/-{self.window:.3f} d | mask {self.mask} d | timing half {self.timing_half:.3f} d, "
              f"need {self.timing_need:.3f} d | BLS durations {self.bls_durations.min():.3f}-{self.bls_durations.max():.3f} d")
        lc = self._download(c.sector)
        self.lc_clean = lc.remove_nans().normalize()
        t, f = arr(self.lc_clean.time), arr(self.lc_clean.flux)
        print(f"{len(t)} points | {t.min():.2f} to {t.max():.2f} BTJD | cadence {np.median(np.diff(t)) * 86400:.0f} s"
              f" | flux column {c.flux_column}")
        for i in np.where(np.diff(t) > 0.5)[0]:
            print(f"Gap: {t[i]:.2f} to {t[i + 1]:.2f} BTJD ({t[i + 1] - t[i]:.2f} d)")
        if plot:
            fig, ax = plt.subplots(figsize=(11, 3.5))
            ax.plot(t, f, ".", ms=1, color="k")
            ax.set_xlabel("Observation time [BTJD]"); ax.set_ylabel("Normalised flux")
            ax.set_title(f"{c.target}, TESS Sector {c.sector} ({c.exptime} s), after cleaning")
            self._save("s1_lightcurve"); plt.show()
        self.done.add("stage1_data")

    # ---- Stage 2 ----
    def stage2_bls(self, plot=True):
        """Flatten without a mask, BLS period search, fold. Starting guesses only."""
        self._need("stage1_data")
        c = self.cfg
        lc_flat = self.lc_clean.flatten(window_length=c.window_length)
        periods = np.linspace(*c.period_range, c.n_periods)
        bls = lc_flat.to_periodogram(method="bls", period=periods, duration=self.bls_durations)
        self.P_bls = float(arr(bls.period_at_max_power))
        self.T0_bls = float(arr(bls.transit_time_at_max_power))
        dur = float(arr(bls.duration_at_max_power))
        dep = float(arr(bls.depth_at_max_power))
        print(f"BLS period   = {self.P_bls:.5f} d  (grid step {np.diff(periods)[0] * 86400:.0f} s)")
        print(f"BLS T0       = {self.T0_bls:.4f} BTJD")
        print(f"BLS duration = {dur:.3f} d = {dur * 24:.2f} h (only {len(self.bls_durations)} trial values)")
        print(f"BLS depth    = {dep * 1e6:.0f} ppm")
        print(f"Literature P = {c.lit_P[0]} d -> difference {(self.P_bls - c.lit_P[0]) * 86400:.0f} s")
        if plot:
            fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 3.8))
            ax1.plot(arr(bls.period), arr(bls.power), lw=0.7, color="k")
            for m, lab in [(1, "P"), (2, "2P"), (3, "3P")]:
                ax1.axvline(m * self.P_bls, color="r", ls=":", lw=1)
                ax1.text(m * self.P_bls, ax1.get_ylim()[1] * 0.95, lab, color="r", ha="center")
            ax1.set_xlabel("Trial period [d]"); ax1.set_ylabel("BLS power"); ax1.set_title("BLS periodogram")
            ph0 = phase(arr(lc_flat.time), self.T0_bls, self.P_bls)
            ax2.plot(ph0 * 24, arr(lc_flat.flux), ".", ms=1, color="k")
            ax2.set_xlim(-2.5 * self.T14_lit * 24, 2.5 * self.T14_lit * 24)
            ax2.set_xlabel("Time from mid-transit [h]"); ax2.set_ylabel("Normalised flux")
            ax2.set_title("Folded on BLS period (no mask)")
            self._save("s2_bls"); plt.show()
        self.done.add("stage2_bls")

    # ---- Stage 3 ----
    def stage3_select(self, tests=(None, 0.5, 0.8, 1.0, 1.5, 2.0, 3.0), plot=True):
        """3a: mask-width sensitivity (widths in units of T14). 3b: flatten with the chosen mask, select points."""
        self._need("stage2_bls")
        c, T = self.cfg, self.T14_lit
        t_all = arr(self.lc_clean.time)
        rows = []
        if plot:
            fig, ax = plt.subplots(figsize=(9, 4.5))
        for fac in tests:
            width = None if fac is None else fac * T
            lcf = self._flatten(self.lc_clean, self.T0_bls, self.P_bls, width)
            ph, fl = phase(arr(lcf.time), self.T0_bls, self.P_bls), arr(lcf.flux)
            centre = np.abs(ph) < 0.15 * T
            oot = (np.abs(ph) > T / 2 + 0.01) & (np.abs(ph) < self.window)
            depth = np.median(fl[oot]) - np.median(fl[centre])
            mad = 1.4826 * np.median(np.abs(fl[oot] - np.median(fl[oot])))
            frac = 0 if width is None else np.mean(np.abs(phase(t_all, self.T0_bls, self.P_bls)) < width / 2)
            rows.append((fac, frac, depth, mad))
            if plot:
                edges = np.arange(-self.window, self.window + 1e-9, 4 / 1440)
                idx = np.digitize(ph, edges) - 1
                ok = [j for j in range(len(edges) - 1) if np.sum(idx == j) > 5]
                ax.plot(np.array([ph[idx == j].mean() for j in ok]) * 24, [np.median(fl[idx == j]) for j in ok],
                        ".-", ms=3, lw=0.8, label=f"mask {fac} x T14" if fac else "no mask")
        if plot:
            ax.set_xlabel("Time from mid-transit [h]"); ax.set_ylabel("Normalised flux (4-min bins)")
            ax.legend(fontsize=8); ax.set_title("Effect of mask width on the folded transit")
            self._save("s3_mask_sensitivity"); plt.show()
        print(f"{'mask/T14':>9} {'masked %':>9} {'depth [ppm]':>12} {'OOT scatter [ppm]':>18}")
        for fac, frac, depth, mad in rows:
            print(f"{str(fac):>9} {frac * 100:9.1f} {depth * 1e6:12.0f} {mad * 1e6:18.0f}")

        # 3b: final selection
        lc_flat2 = self._flatten(self.lc_clean, self.T0_bls, self.P_bls, self.mask)
        print(f"\nMask width = {self.mask} d = {self.mask * 24:.2f} h ({c.mask_factor} x T14)")
        t_f, fl_f, er_f = arr(lc_flat2.time), arr(lc_flat2.flux), arr(lc_flat2.flux_err)
        ph_f = phase(t_f, self.T0_bls, self.P_bls)
        c_flux = np.isfinite(fl_f)
        c_err = np.isfinite(er_f) & (er_f > 0)
        c_win = np.abs(ph_f) < self.window
        keep = c_flux & c_err & c_win
        print(f"All points:            {len(t_f)}")
        print(f"Bad flux:              {np.sum(~c_flux)}")
        print(f"Bad uncertainty:       {np.sum(~c_err)}")
        print(f"Outside +/-{self.window:.3f} d:  {np.sum(~c_win)}")
        print(f"Kept for fitting:      {keep.sum()} ({keep.mean() * 100:.1f}%)")
        self.t_f, self.fl_f, self.er_f = t_f, fl_f, er_f
        self.x, self.y, self.yerr, self.x_t = ph_f[keep], fl_f[keep], er_f[keep], t_f[keep]
        oot = np.abs(self.x) > T / 2 + 0.01
        med = np.median(self.y[oot]); mad = 1.4826 * np.median(np.abs(self.y[oot] - med))
        print(f"Out-of-transit points beyond 5 sigma: {np.sum(np.abs(self.y[oot] - med) > 5 * mad)} (kept)")
        print(f"Median flux_err = {np.median(self.yerr) * 1e6:.0f} ppm vs measured OOT scatter = {mad * 1e6:.0f} ppm")
        self.done.add("stage3_select")

    # ---- Stage 4 ----
    def stage4_first_fit(self, plot=True):
        """Least-squares fit of dt0, k, a/Rs, b, f0 to phase bins."""
        self._need("stage3_select")
        c = self.cfg
        xb, yb, eb = bin_phase(self.x, self.y, self.yerr, c.bin_min, self.window)
        print("Bins:", len(xb), "| points per bin ~", round(len(self.x) / len(xb)))

        def f(ph, dt0, k, a, b, f0):
            return f0 * self.model(ph - dt0, k, a, b, self.P_bls)

        p0 = [0.0, c.lit["Rp/Rs"][0], c.lit["a/Rs"][0], c.lit["b"][0], 1.0]
        lo = [-0.02, c.bounds_k[0], c.bounds_a[0], 0.0, c.bounds_f0[0]]
        hi = [0.02, c.bounds_k[1], c.bounds_a[1], 1.0, c.bounds_f0[1]]
        popt, pcov = curve_fit(f, xb, yb, p0=p0, sigma=eb, absolute_sigma=True, bounds=(lo, hi),
                               max_nfev=c.fit_max_nfev)
        res = yb - f(xb, *popt)
        chi2r = np.sum((res / eb) ** 2) / (len(xb) - len(popt))
        perr = np.sqrt(np.diag(pcov)) * np.sqrt(max(chi2r, 1))
        for nm, v, e in zip(["dt0 [d]", "Rp/Rs", "a/Rs", "b", "f0"], popt, perr):
            print(f"{nm:8s} = {v:.5f} +/- {e:.5f}")
        self.p4 = popt
        print(f"i = {np.degrees(np.arccos(popt[3] / popt[2])):.2f} deg | reduced chi2 = {chi2r:.2f} | "
              f"T0 = {self.T0_bls + popt[0]:.5f} BTJD")
        if plot:
            xs = np.linspace(-self.window, self.window, 1500)
            fig, (a1, a2) = plt.subplots(2, 1, figsize=(9, 6), sharex=True, gridspec_kw={"height_ratios": [3, 1]})
            a1.plot(self.x * 24, self.y, ".", ms=1, color="0.75", label=f"{c.exptime}-s data")
            a1.errorbar(xb * 24, yb, eb, fmt=".", color="k", ms=3, label=f"{c.bin_min}-min phase bins")
            a1.plot(xs * 24, f(xs, *popt), "r", lw=1.5, label="Model")
            a1.set_ylabel("Normalised flux"); a1.legend(fontsize=8)
            a2.errorbar(xb * 24, res * 1e6, eb * 1e6, fmt=".", color="k", ms=3); a2.axhline(0, color="r")
            a2.set_ylabel("Residuals [ppm]"); a2.set_xlabel("Time from mid-transit [h]")
            self._save("s4_first_fit"); plt.show()
        self.done.add("stage4_first_fit")

    # ---- Stage 5 ----
    def stage5_ephemeris(self, plot=True):
        """Individual transit times in the main sector and a linear ephemeris."""
        self._need("stage4_first_fit")
        c = self.cfg
        dt0, k, a, b, f0 = self.p4
        ok = np.isfinite(self.fl_f) & np.isfinite(self.er_f) & (self.er_f > 0)
        tt = transit_times(self.t_f[ok], self.fl_f[ok], self.er_f[ok], self.T0_bls + dt0, self.P_bls,
                           k, a, b, f0, c.u1, c.u2, self.timing_half, self.timing_need, c.exptime)
        E, T, Te = tt[:, 0], tt[:, 1], tt[:, 2]
        self.tt5 = tt                                       # (epoch, t_mid, error) of the main sector
        print("Transits measured:", len(E), "| median timing error:", f"{np.median(Te) * 86400:.0f} s")
        coef, cov = np.polyfit(E, T, 1, w=1 / Te, cov="unscaled")
        self.P_new, self.T0_new = coef
        self.P_err, self.T0_err = np.sqrt(np.diag(cov))
        self.eph_cov = cov                                  # (P, T0) covariance, used for the Stage 8 scan width
        oc = T - (self.T0_new + self.P_new * E)
        self.n_timed = len(E)
        print(f"P  = {self.P_new:.6f} +/- {self.P_err:.6f} d   (literature {c.lit_P[0]} +/- {c.lit_P[1]})")
        print(f"T0 = {self.T0_new:.5f} +/- {self.T0_err:.5f} BTJD")
        print(f"O-C reduced chi2 = {np.sum((oc / Te) ** 2) / (len(E) - 2):.2f}")
        if plot:
            plt.figure(figsize=(9, 3.5))
            plt.errorbar(E, oc * 1440, Te * 1440, fmt="o", ms=4); plt.axhline(0, color="r")
            plt.xlabel("Epoch"); plt.ylabel("O − C [min]")
            plt.title(f"Sector {c.sector}: individual transit times")
            self._save("s5_o_minus_c"); plt.show()
        self.done.add("stage5_ephemeris")

    # ---- Stage 6 ----
    def stage6_mcmc(self, plot=True):
        """Re-fold on the refined ephemeris; MCMC for k, a/Rs, b, f0 with flat priors."""
        self._need("stage5_ephemeris")
        import emcee, corner
        c = self.cfg
        ph6 = phase(self.x_t, self.T0_new, self.P_new)
        xb, yb, eb = bin_phase(ph6, self.y, self.yerr, c.bin_min, self.window)

        def m6(ph, k, a, b, f0):
            return f0 * self.model(ph, k, a, b, self.P_new)

        lo = [c.bounds_k[0], c.bounds_a[0], 0.0, c.bounds_f0[0]]
        hi = [c.bounds_k[1], c.bounds_a[1], 1.0, c.bounds_f0[1]]
        p6, _ = curve_fit(m6, xb, yb, p0=list(self.p4[1:]), sigma=eb, absolute_sigma=True, bounds=(lo, hi),
                               max_nfev=c.fit_max_nfev)
        chi2r = np.sum(((yb - m6(xb, *p6)) / eb) ** 2) / (len(xb) - 4)
        ebs = eb * np.sqrt(max(chi2r, 1))
        print(f"Least-squares reduced chi2 = {chi2r:.2f} -> bin errors scaled by {np.sqrt(max(chi2r, 1)):.2f}")

        def log_prob(th):
            k, a, b, f0 = th
            if not (lo[0] < k < hi[0] and lo[1] < a < hi[1] and 0 <= b < 1 and lo[3] < f0 < hi[3]):
                return -np.inf                                    # flat priors inside these limits
            return -0.5 * np.sum(((yb - m6(xb, *th)) / ebs) ** 2)  # Gaussian likelihood

        np.random.seed(c.seed)                                    # emcee uses the global NumPy generator
        start = p6 + 1e-5 * np.random.randn(c.nwalkers, 4)
        sampler = emcee.EnsembleSampler(c.nwalkers, 4, log_prob)
        t_s = time.time()
        sampler.run_mcmc(start, c.nsteps, progress=False)
        print(f"MCMC time: {(time.time() - t_s) / 60:.1f} min")
        tau = sampler.get_autocorr_time(tol=0)
        print("Autocorrelation time tau:", np.round(tau, 0), f"| chain/tau = {c.nsteps / tau.max():.0f} (want > 50)")
        print(f"Acceptance fraction: {np.mean(sampler.acceptance_fraction):.2f}")
        flat = sampler.get_chain(discard=c.burn, flat=True, thin=max(1, int(tau.min() / 2)))
        names = ["Rp/Rs", "a/Rs", "b", "f0"]
        post = {}
        for i, nm in enumerate(names):
            l, md, h = np.percentile(flat[:, i], [16, 50, 84])
            post[nm] = (md, (h - l) / 2)
            print(f"{nm:6s} = {md:.5f}  +{h - md:.5f} / -{md - l:.5f}")
        inc = np.degrees(np.arccos(flat[:, 2] / flat[:, 1]))
        l, md, h = np.percentile(inc, [16, 50, 84]); post["i [deg]"] = (md, (h - l) / 2)
        print(f"i      = {md:.2f}  +{h - md:.2f} / -{md - l:.2f} deg")
        self.flat, self.post, self.m6 = flat, post, m6
        self.tau_ratio = float(c.nsteps / tau.max())
        if plot:
            fig = corner.corner(flat, labels=names, show_titles=True, title_fmt=".4f")
            fig.savefig(self.cfg.figdir / "s6_corner.png", dpi=120, bbox_inches="tight"); plt.show()
        self.done.add("stage6_mcmc")

    # ---- Stage 7 ----
    def stage7_results(self, plot=True):
        """Compare with the literature, final figure, save results/<planet>_s<sector>[_variant].json."""
        self._need("stage6_mcmc")
        c = self.cfg
        med = np.median(self.flat, axis=0)
        k, a, b, f0 = med
        T14 = t14(self.P_new, k, a, b)
        depth = 1 - self.model(np.array([0.0]), k, a, b, self.P_new)[0]
        self.med = med
        print(f"{'Parameter':10s} {'This work':>20s} {c.lit_ref:>22s} {'diff':>6s}")
        for nm in ["Rp/Rs", "a/Rs", "b", "i [deg]"]:
            v, e = self.post[nm]; L, Le = c.lit[nm]
            print(f"{nm:10s} {v:12.5f} +/- {e:.5f} {L:12.5f} +/- {Le:.5f} {abs(v - L) / np.hypot(e, Le):5.1f}s")
        print(f"{'P [d]':10s} {self.P_new:12.6f} +/- {self.P_err:.6f} {c.lit_P[0]:12.6f} +/- {c.lit_P[1]:.6f} "
              f"{abs(self.P_new - c.lit_P[0]) / np.hypot(self.P_err, c.lit_P[1]):5.1f}s")
        print(f"T14 = {T14 * 24:.3f} h | central depth = {depth * 1e6:.0f} ppm | baseline offset = {(f0 - 1) * 1e6:.0f} ppm")
        # Red noise in the unbinned residuals (reported only; no error is changed by it)
        res = self.y - self.m6(phase(self.x_t, self.T0_new, self.P_new), *med)
        self.beta_bins, self.beta = red_noise_beta(self.x_t, res, c.exptime)
        print("Red-noise beta (time averaging):",
              ", ".join(f"{bm} min {v:.2f}" for bm, v in self.beta_bins.items()), f"| median {self.beta:.2f}")
        if plot:
            ph = phase(self.x_t, self.T0_new, self.P_new)
            xb, yb, eb = bin_phase(ph, self.y, self.yerr, 5, self.window)
            xs = np.linspace(-self.window, self.window, 1500)
            fig, (u, d) = plt.subplots(2, 1, figsize=(8, 5.5), sharex=True, gridspec_kw={"height_ratios": [3, 1]})
            u.plot(ph * 24, self.y, ".", ms=1, color="0.8", label=f"TESS S{c.sector}, {c.exptime}-s")
            u.errorbar(xb * 24, yb, eb, fmt="o", ms=3, color="k", label="5-min bins")
            u.plot(xs * 24, self.m6(xs, *med), "r", lw=1.5, label="MCMC median model")
            u.set_ylabel("Normalised flux"); u.legend(fontsize=8); u.set_title(c.planet)
            d.errorbar(xb * 24, (yb - self.m6(xb, *med)) * 1e6, eb * 1e6, fmt="o", ms=3, color="k"); d.axhline(0, color="r")
            d.set_xlabel("Time from mid-transit [h]"); d.set_ylabel("Residuals [ppm]")
            self._save("s7_transit_fit"); plt.show()
        name = f"{c.slug}_s{c.sector}" + (f"_{c.variant}" if c.variant else "")
        results = {"planet": c.planet, "sector": c.sector, "exptime_s": c.exptime, "flux_column": c.flux_column,
                   "mask_d": self.mask, "window_d": round(self.window, 4), "n_points": int(len(self.x)),
                   "n_transits_timed": int(self.n_timed), "P_d": [self.P_new, self.P_err],
                   "T0_btjd": [self.T0_new, self.T0_err],
                   **{k_: list(map(float, v)) for k_, v in self.post.items()},
                   "T14_h": float(T14 * 24), "depth_ppm": float(depth * 1e6), "chain_over_tau": self.tau_ratio,
                   "beta_red": self.beta, "beta_red_bins_min": {str(k_): v for k_, v in self.beta_bins.items()},
                   "u1u2_fixed": [c.u1, c.u2], "literature": c.lit_ref}
        path = c.resdir / f"{name}.json"
        path.write_text(json.dumps(results, indent=2))
        print("Saved", path.relative_to(ROOT))
        self.done.add("stage7_results")

    # ---- Stage 8 ----
    def stage8_timing(self, plot=True):
        """Time every complete transit in all sectors; constant vs changing period (BIC)."""
        self._need("stage7_results")
        import lightkurve as lk
        c = self.cfg
        k, a, b, f0 = self.med
        if c.timing_sectors is None:
            sr = self._select_target(lk.search_lightcurve(c.target, mission="TESS", author="SPOC", exptime=c.exptime))
            sectors = sorted(set(int(m.split()[-1]) for m in sr.mission))
        else:
            sectors = list(c.timing_sectors)
        print(f"{c.exptime}-s sectors:", sectors)
        all_tt, all_sec = [], []
        # Running ephemeris: start from the main sector, then take the other sectors nearest-first, refitting
        # on all TESS times so far after each one. A one-sector period extrapolated over years can drift by
        # more than the +/-0.01 d timing scan (found on WASP-43 b: Sector 9 alone predicted Sector 62 ~15 min
        # late, so no transit was timed). Epoch 0 stays at T0_new, so the epoch numbering does not change.
        # The scan half-width is 5 sigma of the predicted mid-time (from the ephemeris covariance), at least
        # 0.01 d: on TrES-1 b, Sector 14 alone (P error 6.8e-5 d) predicted Sector 40 ~35 min off.
        T0r, Pr = self.T0_new, self.P_new
        cov = self.eph_cov                                  # order (P, T0), as np.polyfit
        for s in sorted(sectors, key=lambda x: (abs(x - c.sector), x)):
            try:
                l = self._download(s)
            except Exception as err:
                # A sector that MAST lists but that cannot be downloaded is a failure, not a skip: skipping it
                # silently changes the result with network luck (found in the v1.0 re-run: WASP-48 b lost
                # Sector 82 when the connection dropped, 147 instead of 156 times, with no error).
                raise RuntimeError(f"Sector {s}: download failed after retries ({err}); re-run later") from err
            l = self._flatten(l.remove_nans().normalize(), T0r, Pr, self.mask)
            ts, fs, es = arr(l.time), arr(l.flux), arr(l.flux_err)
            g = np.isfinite(fs) & np.isfinite(es) & (es > 0)
            Em = np.round((np.median(ts[g]) - T0r) / Pr)
            sig = np.sqrt(Em ** 2 * cov[0, 0] + 2 * Em * cov[0, 1] + cov[1, 1])
            scan = max(0.01, 5 * sig)
            r = transit_times(ts[g], fs[g], es[g], T0r, Pr, k, a, b, f0, c.u1, c.u2,
                              self.timing_half, self.timing_need, c.exptime, scan=scan)
            msg = f"Sector {s}: {len(r)} transits | prediction 1 sigma {sig * 1440:.1f} min, scan +/-{scan * 1440:.0f} min"
            if len(r):
                all_tt.append(r); all_sec += [s] * len(r)
                off = (r[:, 1] - (T0r + r[:, 0] * Pr)) * 1440
                msg += f" | median offset from predicted {np.median(off):+.1f} min"
                TTs = np.vstack(all_tt)
                if len(np.unique(TTs[:, 0])) >= 2:
                    (Pr, T0r), cov = np.polyfit(TTs[:, 0], TTs[:, 1], 1, w=1 / TTs[:, 2], cov="unscaled")
            print(msg)
        TT = np.vstack(all_tt); sec = np.array(all_sec)
        o = np.argsort(TT[:, 0]); TT, sec = TT[o], sec[o]                 # back to time order
        E, Tm, Te = TT[:, 0], TT[:, 1], TT[:, 2]
        fits = {"tess": fit_period_change(E, Tm, Te, "TESS only")}

        # Optional: published (pre-TESS) times, on the same epoch numbering
        Ea = E; Ta = Tm; Tea = Te; seca = sec
        if c.literature_times:
            Tl, Tel, refl = load_literature_times(c.literature_times, c.literature_system)
            Pt, T0t = fits["tess"]["c_lin"]                 # all-TESS linear ephemeris, same epoch zero
            El = np.round((Tl - T0t) / Pt)
            ph_off = (Tl - T0t) / Pt - El
            print(f"Literature epochs {int(El.min())} to {int(El.max())} | max offset from TESS linear ephemeris "
                  f"{np.abs(ph_off).max() * Pt * 1440:.1f} min (must be << P/2 = {Pt / 2 * 1440:.0f} min)")
            Ea = np.concatenate([El, E]); Ta = np.concatenate([Tl, Tm]); Tea = np.concatenate([Tel, Te])
            seca = np.concatenate([np.zeros(len(El), int), sec])        # sector 0 = literature
            fits["all"] = fit_period_change(Ea, Ta, Tea, "literature + TESS")
            # Report (do not drop) literature times far from the quadratic ephemeris
            zl = (Tl - np.polyval(fits["all"]["c_quad"], El)) / Tel
            far = np.abs(zl) > 5
            print(f"Literature times > 5 sigma from the quadratic ephemeris: {far.sum()} of {len(zl)} (kept)")
            for j in np.where(far)[0]:
                print(f"  epoch {int(El[j])}: {zl[j]:+.1f} sigma, error {Tel[j] * 86400:.0f} s, {refl[j]}")

        self.timing = {"sectors": sectors, **{k_: {kk: vv for kk, vv in v.items() if not kk.startswith("c_")}
                                               for k_, v in fits.items()}}
        if plot:
            main = fits.get("all", fits["tess"])
            c1, c2 = main["c_lin"], main["c_quad"]
            fig, axes = plt.subplots(1, 2 if c.literature_times else 1, figsize=(12 if c.literature_times else 10, 4),
                                     squeeze=False)
            ax = axes[0, 0]
            oc = (Ta - np.polyval(c1, Ea)) * 1440
            if c.literature_times:
                q = seca == 0
                ax.errorbar(Ea[q], oc[q], Tea[q] * 1440, fmt="o", ms=3, color="0.6", label="literature")
            q = seca > 0
            ax.errorbar(Ea[q], oc[q], Tea[q] * 1440, fmt="o", ms=3, color="C0", label="TESS (this work)")
            Eg = np.linspace(Ea.min(), Ea.max(), 300)
            ax.plot(Eg, (np.polyval(c2, Eg) - np.polyval(c1, Eg)) * 1440, "k--", label="quadratic")
            ax.axhline(0, color="r"); ax.set_xlabel("Epoch"); ax.set_ylabel("O − C [min]"); ax.legend(fontsize=8)
            ax.set_title(f"{c.planet}: all transit times" if c.literature_times else
                         f"{c.planet}: TESS transit times, sectors {min(sectors)}–{max(sectors)}")
            if c.literature_times:                                    # TESS only, per sector
                ax2 = axes[0, 1]
                t1, t2 = fits["tess"]["c_lin"], fits["tess"]["c_quad"]
                for s in np.unique(sec):
                    q = sec == s
                    ax2.errorbar(E[q], (Tm[q] - np.polyval(t1, E[q])) * 1440, Te[q] * 1440, fmt="o", ms=3, label=f"S{s}")
                Eg = np.linspace(E.min(), E.max(), 300)
                ax2.plot(Eg, (np.polyval(t2, Eg) - np.polyval(t1, Eg)) * 1440, "k--")
                ax2.axhline(0, color="r"); ax2.set_xlabel("Epoch"); ax2.legend(fontsize=7, ncol=3)
                ax2.set_title("TESS only")
            plt.tight_layout()
            plt.savefig(c.figdir.parent / "s8_multisector_oc.png", dpi=150, bbox_inches="tight"); plt.show()
        path = c.resdir / f"{c.slug}_transit_times.csv"
        np.savetxt(path, np.column_stack([E, Tm, Te, sec]), delimiter=",",
                   header="epoch,t_mid_btjd,err_d,sector", comments="", fmt=["%d", "%.6f", "%.6f", "%d"])
        print("Saved TESS transit times to", path.relative_to(ROOT))
        tpath = c.resdir / f"{c.slug}_timing.json"
        tpath.write_text(json.dumps(self.timing, indent=2))
        print("Saved timing fits to", tpath.relative_to(ROOT))
        self.done.add("stage8_timing")

    def run_all(self, plot=True):
        for st in [self.stage1_data, self.stage2_bls, self.stage3_select, self.stage4_first_fit,
                   self.stage5_ephemeris, self.stage6_mcmc, self.stage7_results, self.stage8_timing]:
            print(f"\n===== {st.__name__} =====")
            st(plot=plot)
