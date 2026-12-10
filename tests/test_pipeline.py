r"""Unit tests for tess_pipeline.py. Run: .venv\Scripts\python.exe -m pytest tests -q

Each test compares a pipeline function with an independent result: an exact formula, a known input, or a
seeded simulation. Tolerances are set from the method's own accuracy (e.g. the 100-ring integration).
"""
import sys
from pathlib import Path
import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import tess_pipeline as tp


def overlap_uniform(z, k):
    """Exact blocked fraction of a uniform stellar disc (radius 1) by a planet of radius k at distance z."""
    z = np.asarray(z, float)
    out = np.zeros_like(z)
    full = z <= 1 - k
    out[full] = k ** 2
    part = (z > 1 - k) & (z < 1 + k)
    zp = z[part]
    k0 = np.arccos(np.clip((zp ** 2 + k ** 2 - 1) / (2 * zp * k), -1, 1))
    k1 = np.arccos(np.clip((zp ** 2 + 1 - k ** 2) / (2 * zp), -1, 1))
    out[part] = (k ** 2 * k0 + k1 - 0.5 * np.sqrt(np.clip(4 * zp ** 2 - (1 + zp ** 2 - k ** 2) ** 2, 0, None))) / np.pi
    return out


# ---------------------------------------------------------------- phase (the modulo formula)
def test_phase_range_and_period():
    t = np.linspace(-50, 50, 10001)
    ph = tp.phase(t, 1.3, 2.7)
    assert ph.min() >= -2.7 / 2 and ph.max() < 2.7 / 2
    d = tp.phase(t + 2.7 * 7, 1.3, 2.7) - ph                                   # whole orbits change nothing;
    assert np.allclose((d + 1.35) % 2.7 - 1.35, 0, atol=1e-9)                  # -P/2 and +P/2 are the same phase
    assert tp.phase(np.array([1.3]), 1.3, 2.7)[0] == 0                         # mid-transit -> 0


# ---------------------------------------------------------------- transit model
@pytest.mark.parametrize("k", [0.05, 0.10, 0.15])
@pytest.mark.parametrize("b", [0.0, 0.5, 0.8, 0.95])
def test_model_uniform_disc_matches_exact_overlap(k, b):
    """u1 = u2 = 0: flux = 1 - overlap area / pi, checked along a whole transit."""
    P, a = 2.0, 6.0
    ph = np.linspace(-0.12, 0.12, 2001)
    phi = 2 * np.pi * ph / P
    z = np.sqrt((a * np.sin(phi)) ** 2 + (b * np.cos(phi)) ** 2)
    model = tp.transit_model(ph, k, a, b, P, 0.0, 0.0)
    exact = 1 - overlap_uniform(z, k)
    assert np.max(np.abs(model - exact)) < 2e-3 * k ** 2          # 0.2 % of the depth (ring integration)


def test_model_small_planet_centre_depth_limb_darkened():
    """Small planet at disc centre: depth = k^2 * I(1) / <I> = k^2 / (1 - u1/3 - u2/6)."""
    k, u1, u2 = 0.01, 0.4, 0.25
    depth = 1 - tp.transit_model(np.array([0.0]), k, 8.0, 0.0, 3.0, u1, u2)[0]
    assert depth == pytest.approx(k ** 2 / (1 - u1 / 3 - u2 / 6), rel=1e-3)


def test_model_out_of_transit_symmetric_and_no_secondary():
    P, k, a, b = 1.5, 0.12, 4.0, 0.4
    T14 = tp.t14(P, k, a, b)
    ph = np.linspace(-P / 2, P / 2, 4001)
    f = tp.transit_model(ph, k, a, b, P, 0.3, 0.2)
    assert np.all(f[np.abs(ph) > T14 / 2 * 1.001] == 1.0)             # flat outside, including phase 0.5
    assert np.allclose(f, f[::-1], atol=1e-12)                        # symmetric about mid-transit
    inside = np.abs(ph) < T14 / 2 * 0.999
    assert np.all(f[inside] < 1.0)                                    # t14 agrees with first/last contact


# ---------------------------------------------------------------- binning
def test_bin_phase_weighted_mean():
    ph = np.array([0.0001, 0.0002, 0.0003])
    fl = np.array([1.0, 2.0, 4.0])
    er = np.array([1.0, 1.0, 2.0])
    xb, yb, eb = tp.bin_phase(ph, fl, er, width_min=2, lim=0.01)
    w = 1 / er ** 2
    assert yb[0] == pytest.approx(np.sum(w * fl) / w.sum())
    assert eb[0] == pytest.approx(1 / np.sqrt(w.sum()))


# ---------------------------------------------------------------- red noise
def test_beta_white_noise_is_one():
    rng = np.random.default_rng(1)
    t = np.arange(20000) * 120 / 86400
    _, beta = tp.red_noise_beta(t, rng.normal(0, 1e-3, t.size), 120)
    assert beta == pytest.approx(1.0, abs=0.06)


def test_beta_correlated_noise_above_one():
    rng = np.random.default_rng(2)
    t = np.arange(20000) * 120 / 86400
    r = np.convolve(rng.normal(0, 1e-3, t.size), np.ones(10) / 10, "same")    # 20-min correlation
    _, beta = tp.red_noise_beta(t, r, 120)
    assert beta > 1.8


# ---------------------------------------------------------------- transit times (seeded simulation)
def test_transit_times_unbiased_with_right_errors():
    """White noise at the quoted errors: mid-times unbiased and pulls with std ~ 1."""
    rng = np.random.default_rng(3)
    P, T0, k, a, b, u1, u2 = 2.2, 0.37, 0.11, 7.0, 0.3, 0.3, 0.25
    t = np.arange(0, 120, 120 / 86400)
    sig = 1.5e-3
    f = tp.transit_model(tp.phase(t, T0, P), k, a, b, P, u1, u2) + rng.normal(0, sig, t.size)
    e = np.full(t.size, sig)
    T14 = tp.t14(P, k, a, b)
    tt = tp.transit_times(t, f, e, T0, P, k, a, b, 1.0, u1, u2, T14 / 2 + T14, T14 / 2 + 0.025, 120)
    pull = (tt[:, 1] - (T0 + tt[:, 0] * P)) / tt[:, 2]
    assert len(tt) >= 50
    assert abs(pull.mean()) < 3 / np.sqrt(len(pull))                 # no bias (3 sigma of the mean)
    assert 0.8 < pull.std(ddof=1) < 1.2


# ---------------------------------------------------------------- period change
def test_fit_period_change_recovers_injected_dpdt(capsys):
    P, T0 = 1.5, 100.0
    E = np.arange(0, 3000, 25).astype(float)
    dPdE = -2e-9                                                      # d per orbit
    T = T0 + P * E + 0.5 * dPdE * E ** 2
    Te = np.full(E.size, 1e-4)
    rng = np.random.default_rng(4)
    r = tp.fit_period_change(E, T + rng.normal(0, 1e-4, E.size), Te, "test")
    ms, ms_err = r["dPdt_ms_yr"]
    expected = dPdE * 365.25 * 86400 * 1000 / P
    assert abs(ms - expected) < 4 * ms_err
    assert r["dBIC"] > 10


# ---------------------------------------------------------------- target selection (several TICs for one name)
class _FakeSearch:
    """Stand-in for lightkurve's SearchResult: target_name column and boolean-mask indexing."""
    def __init__(self, names):
        self.target_name = np.array(names)
    def __getitem__(self, mask):
        return _FakeSearch(list(self.target_name[mask]))
    def __len__(self):
        return len(self.target_name)


def _run(tic=None):
    cfg = tp.Config(target="X", planet="X b", sector=1, u1=0.4, u2=0.2,
                    lit={"Rp/Rs": (0.1, 0.01), "a/Rs": (5.0, 0.1), "b": (0.3, 0.1), "i [deg]": (87, 1)},
                    lit_P=(2.0, 1e-6), lit_ref="test", tic=tic)
    return tp.Run(cfg)


def test_select_target_refuses_to_guess():
    with pytest.raises(RuntimeError, match="Several TIC"):
        _run()._select_target(_FakeSearch(["1425441230", "1425441246"]))


def test_select_target_keeps_the_given_tic():
    sr = _run(tic=1425441246)._select_target(_FakeSearch(["1425441230", "1425441246", "1425441246"]))
    assert list(sr.target_name) == ["1425441246", "1425441246"]


def test_select_target_single_name_unchanged_and_missing_tic_fails():
    assert len(_run()._select_target(_FakeSearch(["7", "7"]))) == 2
    with pytest.raises(RuntimeError, match="not among"):
        _run(tic=5)._select_target(_FakeSearch(["7"]))
