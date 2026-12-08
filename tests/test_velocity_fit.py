# Copyright (c) 2026 California Institute of Technology ("Caltech").
# U.S. Government sponsorship acknowledged.
# SPDX-License-Identifier: Apache-2.0
"""VelocityFit: chained blocks and gaps that no pair bridges."""

from __future__ import annotations

from datetime import datetime, timedelta

import numpy as np

from disp2vlm_validation.stack import VelocityFit, decimal_year

SHAPE = (3, 4)
RATE = 0.02  # m/yr


def blocks(starts, per_block=6, step=24, rng=None, noise=0.0):
    """``(ref, sec, disp)``: blocks starting at `starts`; each block chains onto
    the previous one unless the next start is later than its last secondary."""
    out = []
    for s in starts:
        for k in range(1, per_block + 1):
            sec = s + timedelta(days=step * k)
            disp = np.full(SHAPE, RATE * (sec - s).days / 365.25)
            if rng is not None:
                disp = disp + rng.normal(0.0, noise, SHAPE)
            out.append((s, sec, disp))
    return out


def run(epochs, t0, mask=None, **kw):
    fit = VelocityFit(SHAPE, t0, **kw)
    mask = np.ones(SHAPE, bool) if mask is None else mask
    for ref, sec, d in epochs:
        fit.add(ref, decimal_year(sec), d, mask)
    return fit


def test_gap_gets_its_own_intercept():
    a = datetime(2016, 7, 1)
    b = a + timedelta(days=6 * 24 + 3 * 365)  # 3 years with no bridging pair
    ep = blocks([a, b])
    t0 = np.mean([decimal_year(s) for _, s, _ in ep])
    fit = run(ep, t0)
    np.testing.assert_allclose(fit.velocity_mm_yr(), 20.0, rtol=1e-5)
    assert fit.segments == 2 and len(fit.gaps) == 1
    # gluing the blocks (the old behaviour) loses the motion across the gap
    glued = run(ep, t0, gap_days=1e9)
    assert glued.segments == 1
    assert (glued.velocity_mm_yr() < 10.0).all()


def test_connected_blocks_match_polyfit():
    rng = np.random.default_rng(0)
    a = datetime(2017, 1, 1)
    starts = [a + timedelta(days=6 * 24 * i) for i in range(4)]  # each chains on
    ep = blocks(starts, rng=rng, noise=0.003)
    t = np.array([decimal_year(s) for _, s, _ in ep])
    fit = run(ep, t.mean())
    assert fit.segments == 1 and not fit.gaps
    cum, off, last = [], np.zeros(SHAPE), None
    for ref, _, d in ep:
        if last is not None and ref != last[0]:
            off = last[1]
        c = off + d
        cum.append(c)
        last = (ref, c)
    cum = np.array(cum)
    want = np.polyfit(t, cum.reshape(len(t), -1), 1)[0].reshape(SHAPE) * 1000
    np.testing.assert_allclose(fit.velocity_mm_yr(), want, rtol=1e-4)


def test_gap_matches_least_squares_with_two_intercepts_and_nans():
    rng = np.random.default_rng(1)
    a = datetime(2016, 1, 1)
    b = a + timedelta(days=6 * 24 + 1200)
    ep = blocks([a, b], rng=rng, noise=0.004)
    ep[2][2][0, 0] = np.nan  # a missing epoch in one pixel
    t = np.array([decimal_year(s) for _, s, _ in ep])
    seg = np.array([0] * 6 + [1] * 6)
    fit = run(ep, t.mean())
    got = fit.velocity_mm_yr()
    for i, j in np.ndindex(SHAPE):
        y = np.array([d[i, j] for _, _, d in ep])
        y[6:] += y[5]  # chained as VelocityFit chains (any offset: own intercept)
        ok = np.isfinite(y)
        g = np.column_stack([t, seg == 0, seg == 1]).astype(float)[ok]
        want = np.linalg.lstsq(g, y[ok], rcond=None)[0][0] * 1000
        np.testing.assert_allclose(got[i, j], want, rtol=1e-4)


def test_explicit_ref_t_and_one_epoch_segment():
    a, b = 2018.0, 2022.0
    fit = VelocityFit(SHAPE, 2019.0)
    m = np.ones(SHAPE, bool)
    for k in range(1, 7):
        fit.add("A", a + 0.1 * k, np.full(SHAPE, RATE * 0.1 * k), m, ref_t=a)
    fit.add("B", b + 0.1, np.full(SHAPE, 5.0), m, ref_t=b)  # lone epoch: no slope info
    np.testing.assert_allclose(fit.velocity_mm_yr(), 20.0, rtol=1e-5)
    assert fit.segments == 2


def test_too_few_epochs_is_nan():
    assert np.isnan(VelocityFit(SHAPE, 0.0).velocity_mm_yr(min_epochs=5)).all()


# --- coseismic steps -------------------------------------------------------


def series(t, step_t=None, step=0.1, rate=RATE, noise=0.0, rng=None):
    """``(ref, sec, disp)`` of one chained block per year, 12 epochs each, with a
    `step` (m) at decimal year `step_t`; displacement is relative to each block's
    first reference date, as DISP products are."""
    out = []
    t = np.asarray(t, float)
    base = datetime(2000, 1, 1)
    to_dt = lambda x: base + timedelta(days=(x - 2000.0) * 365.25)  # noqa: E731
    truth = rate * (t - t[0]) + (0.0 if step_t is None else step * (t >= step_t))
    ref_i = 0
    for i in range(1, len(t)):
        if (i - 1) % 12 == 0:
            ref_i = i - 1
        d = np.full(SHAPE, truth[i] - truth[ref_i])
        if rng is not None:
            d = d + rng.normal(0.0, noise, SHAPE)
        out.append((to_dt(t[ref_i]), to_dt(t[i]), d))
    return out


def run_t(ep, t0, steps=(), mask=None):
    fit = VelocityFit(SHAPE, t0, steps=steps)
    mask = np.ones(SHAPE, bool) if mask is None else mask
    for ref, sec, d in ep:
        fit.add(ref, decimal_year(sec), d, mask)
    return fit


T = 2016.5 + np.arange(0, 120) / 12.0  # 10 years, monthly
EQ = 2021.69


def test_step_is_fitted_and_removed_from_the_rate():
    ep = series(T, step_t=EQ, step=0.10)
    t0 = T[1:].mean()
    plain = run_t(ep, t0)
    assert (plain.velocity_mm_yr() > 30.0).all()  # the step aliases into the rate
    fit = run_t(ep, t0, steps=[(EQ, None)])
    np.testing.assert_allclose(fit.velocity_mm_yr(), 20.0, rtol=1e-4)
    np.testing.assert_allclose(fit.steps_mm()[0], 100.0, rtol=1e-4)


def test_step_applies_only_inside_its_footprint():
    ep = series(T, step_t=EQ, step=0.10)
    inside = np.zeros(SHAPE, bool)
    inside[:, :2] = True
    ep = [
        (
            r,
            s,
            np.where(
                inside,
                d,
                d - (0.10 * ((decimal_year(s) >= EQ) & (decimal_year(r) < EQ))),
            ),
        )
        for r, s, d in ep
    ]  # outside the footprint: no step at all
    fit = run_t(ep, T[1:].mean(), steps=[(EQ, inside)])
    np.testing.assert_allclose(fit.velocity_mm_yr(), 20.0, rtol=1e-4)
    st = fit.steps_mm()[0]
    np.testing.assert_allclose(st[inside], 100.0, rtol=1e-4)
    assert np.isnan(st[~inside]).all()


def test_step_without_data_on_one_side_is_dropped():
    ep = series(T)
    fit = run_t(ep, T[1:].mean(), steps=[(2030.0, None), (2010.0, None)])
    np.testing.assert_allclose(fit.velocity_mm_yr(), 20.0, rtol=1e-5)
    assert np.isnan(fit.steps_mm()).all()


def test_no_steps_is_the_plain_fit():
    rng = np.random.default_rng(3)
    ep = series(T, rng=rng, noise=0.003)
    t0 = T[1:].mean()
    np.testing.assert_array_equal(
        run_t(ep, t0).velocity_mm_yr(), run_t(ep, t0, steps=[]).velocity_mm_yr()
    )


def test_two_steps_with_a_gap_and_nans_match_least_squares():
    rng = np.random.default_rng(4)
    a = np.arange(0, 36) / 12.0 + 2016.5  # 3 years
    b = np.arange(0, 60) / 12.0 + 2021.0  # gap of ~1.6 yr no pair bridges, then 5 years
    e1, e2 = 2018.2, 2023.4
    ep = series(a, step_t=e1, step=0.05, rng=rng, noise=0.003) + series(
        b, step_t=e2, step=-0.08, rng=rng, noise=0.003
    )
    ep[7][2][0, 0] = np.nan
    t = np.array([decimal_year(s) for _, s, _ in ep])
    t0 = t.mean()
    fit = run_t(ep, t0, steps=[(e1, None), (e2, None)])
    assert fit.segments == 2
    got_v, got_s = fit.velocity_mm_yr(), fit.steps_mm()
    seg = np.array([0] * (len(a) - 1) + [1] * (len(b) - 1))
    for i, j in np.ndindex(SHAPE):
        cum, off, last = [], 0.0, None
        for ref, _, d in ep:
            if last is not None and ref != last[0]:
                off = last[1]
            cum.append(off + d[i, j])
            last = (ref, cum[-1] if np.isfinite(cum[-1]) else off)
        y = np.array(cum)
        ok = np.isfinite(y)
        g = np.column_stack([t - t0, seg == 0, seg == 1, t >= e1, t >= e2]).astype(
            float
        )[ok]
        m = np.linalg.lstsq(g, y[ok], rcond=None)[0]
        np.testing.assert_allclose(got_v[i, j], m[0] * 1000, rtol=1e-4, atol=1e-3)
        np.testing.assert_allclose(got_s[0][i, j], m[3] * 1000, rtol=1e-4, atol=1e-3)
        np.testing.assert_allclose(got_s[1][i, j], m[4] * 1000, rtol=1e-4, atol=1e-3)


def test_step_inside_a_gap_is_dropped_not_solved():
    """A step in a gap no pair bridges is the gap's own intercept: no estimate."""
    a = np.arange(0, 36) / 12.0 + 2016.5
    b = np.arange(0, 48) / 12.0 + 2021.0
    ep = series(a) + series(b)
    t0 = np.mean([decimal_year(s) for _, s, _ in ep])
    fit = run_t(ep, t0, steps=[(2020.0, None)])  # between the two segments
    assert fit.segments == 2
    np.testing.assert_allclose(
        fit.velocity_mm_yr(), run_t(ep, t0).velocity_mm_yr(), rtol=1e-5
    )
    assert np.isnan(fit.steps_mm()).all()


def test_steps_are_stored_on_their_footprints_only():
    """Two overlapping partial footprints, a gap and NaNs: each pixel matches a
    least-squares fit with the steps whose footprint holds it, pixels outside
    every footprint keep the plain slope, and the step sums are only as large
    as the union of the footprints."""
    rng = np.random.default_rng(5)
    a = np.arange(0, 36) / 12.0 + 2016.5
    b = np.arange(0, 60) / 12.0 + 2021.0  # gap no pair bridges
    e1, e2 = 2018.2, 2023.4
    ep = series(a, step_t=e1, step=0.05, rng=rng, noise=0.003) + series(
        b, step_t=e2, step=-0.08, rng=rng, noise=0.003
    )
    ep[9][2][1, 2] = np.nan
    m1 = np.zeros(SHAPE, bool)
    m1[:, :2] = True
    m2 = np.zeros(SHAPE, bool)
    m2[:2, 1:3] = True
    t = np.array([decimal_year(s) for _, s, _ in ep])
    t0 = t.mean()
    fit = run_t(ep, t0, steps=[(e1, m1), (e2, m2)])
    union = m1 | m2
    assert fit.hn[0].size == fit.hy[1].size == union.sum() < m1.size
    assert fit.c_hh is not None and fit.c_hh[(0, 1)].size == union.sum()
    got_v, got_s = fit.velocity_mm_yr(), fit.steps_mm()
    plain = run_t(ep, t0).velocity_mm_yr()
    np.testing.assert_array_equal(got_v[~union], plain[~union])
    seg = np.array([0] * (len(a) - 1) + [1] * (len(b) - 1))
    for i, j in np.ndindex(SHAPE):
        cum, off, last = [], 0.0, None
        for ref, _, d in ep:
            if last is not None and ref != last[0]:
                off = last[1]
            cum.append(off + d[i, j])
            last = (ref, cum[-1] if np.isfinite(cum[-1]) else off)
        y = np.array(cum)
        ok = np.isfinite(y)
        cols = [t - t0, seg == 0, seg == 1]
        on = [m1[i, j], m2[i, j]]
        cols += [t >= e for e, o in zip((e1, e2), on, strict=True) if o]
        m = np.linalg.lstsq(np.column_stack(cols).astype(float)[ok], y[ok], rcond=None)[
            0
        ]
        np.testing.assert_allclose(got_v[i, j], m[0] * 1000, rtol=1e-4, atol=1e-3)
        q = 3
        for k, o in enumerate(on):
            if o:
                np.testing.assert_allclose(
                    got_s[k][i, j], m[q] * 1000, rtol=1e-4, atol=1e-3
                )
                q += 1
            else:
                assert np.isnan(got_s[k][i, j])


def test_velocity_and_steps_share_one_solve(monkeypatch):
    ep = series(T, step_t=EQ, step=0.10)
    fit = run_t(ep, T[1:].mean(), steps=[(EQ, None)])
    calls = []
    real = fit._solve_steps
    monkeypatch.setattr(fit, "_solve_steps", lambda m: calls.append(m) or real(m))
    fit.velocity_mm_yr()
    fit.steps_mm()
    assert calls == [5]
    fit.add(
        *ep[-1][:1], decimal_year(ep[-1][1]) + 0.01, ep[-1][2], np.ones(SHAPE, bool)
    )
    fit.velocity_mm_yr()
    assert calls == [5, 5]  # a new epoch solves again


def test_velocity_without_steps_is_the_plain_fit_from_the_same_sums():
    """The plain rate of a stepped fit is a fit made without steps, exactly."""
    a = np.arange(0, 36) / 12.0 + 2016.5
    b = np.arange(0, 60) / 12.0 + 2021.0  # gap: one intercept per segment
    rng = np.random.default_rng(6)
    ep = series(a, step_t=2018.2, rng=rng, noise=0.003) + series(
        b, rng=rng, noise=0.003
    )
    t0 = np.mean([decimal_year(s) for _, s, _ in ep])
    m = np.zeros(SHAPE, bool)
    m[1:, 1:] = True
    fit = run_t(ep, t0, steps=[(2018.2, m)])
    plain = run_t(ep, t0).velocity_mm_yr()
    np.testing.assert_array_equal(fit.velocity_mm_yr(with_steps=False), plain)
    assert not np.array_equal(fit.velocity_mm_yr(), plain)
