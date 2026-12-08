# Copyright (c) 2026 California Institute of Technology ("Caltech").
# U.S. Government sponsorship acknowledged.
# SPDX-License-Identifier: Apache-2.0
"""DISP stacks, their DISP-CAL products, and chained per-pixel velocities.

Ported from ``trade studies/e2e_validation/validate_stack.py`` (plan T21.2,
T21.4) without hard-coded paths. A stack is the set of DISP-S1 products of a
frame; each epoch may have a DISP-CAL product with the same reference and
secondary dates. Calibrated displacement is ``DISP - calibration``.

Epochs are chained across reference-date blocks as
``opera_utils.disp.create_rebased_displacement`` does: the last cumulative
value of a block is the offset of the next one. A block whose reference date
is not the previous secondary date follows a gap that no pair bridges; the
velocity fit gives each side of such a gap its own intercept.
"""

from __future__ import annotations

import re
from collections.abc import Iterator, Sequence
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

import h5py
import numpy as np

__all__ = [
    "GAP_DAYS",
    "Epoch",
    "VelocityFit",
    "apply_calibration",
    "decimal_year",
    "list_epochs",
    "parse_dates",
    "read_epoch",
    "stream_epochs",
]

PAIR_DATES = re.compile(r"_(\d{8}T\d{6})Z_(\d{8}T\d{6})Z_")
DISP_GLOB = "OPERA_L3_DISP-*.nc"
CAL_GLOB = "OPERA_L4_DISP-CAL-*.nc"
_EPOCH0 = datetime(2000, 1, 1)
DAYS_PER_YEAR = 365.25
#: a block whose reference date is further than this from the previous
#: secondary date follows a gap no pair bridges (`VelocityFit`)
GAP_DAYS = 1.5


def parse_dates(name: str) -> tuple[datetime, datetime]:
    """Return the reference and secondary datetimes of a DISP or DISP-CAL file."""
    m = PAIR_DATES.search(name)
    if m is None:
        msg = f"no _<ref>Z_<sec>Z_ dates in {name!r}"
        raise ValueError(msg)
    ref, sec = m.groups()
    return (
        datetime.strptime(ref, "%Y%m%dT%H%M%S"),
        datetime.strptime(sec, "%Y%m%dT%H%M%S"),
    )


def decimal_year(t: datetime) -> float:
    """Decimal year with 365.25-day years from 2000-01-01."""
    return 2000.0 + (t - _EPOCH0).total_seconds() / 86400.0 / DAYS_PER_YEAR


@dataclass(frozen=True)
class Epoch:
    """One DISP product and, if found, its DISP-CAL product."""

    ref: datetime
    sec: datetime
    disp: Path
    cal: Path | None = None

    @property
    def tag(self) -> str:
        """``<ref>_<sec>`` dates, the key used to match DISP and DISP-CAL."""
        return f"{self.ref:%Y%m%d}_{self.sec:%Y%m%d}"

    @property
    def t(self) -> float:
        """Secondary date as a decimal year."""
        return decimal_year(self.sec)


def _index_cal_products(cal_dir: Path) -> dict[str, Path]:
    """Newest DISP-CAL product per pair tag, searched recursively.

    Accepts both a flat directory and the e2e layout
    ``products/<tag>/OPERA_L4_DISP-CAL-*.nc`` (a ``.done`` marker next to the
    product is honoured when present in any product directory).
    """
    out: dict[str, Path] = {}
    done_dirs = {p.parent for p in Path(cal_dir).rglob(".done")}
    for path in sorted(Path(cal_dir).rglob(CAL_GLOB)):
        if done_dirs and path.parent not in done_dirs:
            continue  # an interrupted e2e product directory
        ref, sec = parse_dates(path.name)
        tag = f"{ref:%Y%m%d}_{sec:%Y%m%d}"
        if tag not in out or path.name > out[tag].name:  # newest production time
            out[tag] = path
    return out


def list_epochs(
    disp_dir: Path | str,
    cal_dir: Path | str | None = None,
    *,
    allow_partial: bool = False,
) -> list[Epoch]:
    """Epochs of a stack sorted by secondary date, each with its CAL product.

    Raises
    ------
    FileNotFoundError
        If `disp_dir` has no DISP product, or a CAL product is missing and
        `allow_partial` is False (then those epochs are skipped instead).

    """
    disp_files = sorted(Path(disp_dir).glob(DISP_GLOB))
    if not disp_files:
        msg = f"no {DISP_GLOB} in {disp_dir}"
        raise FileNotFoundError(msg)
    cal_index = _index_cal_products(Path(cal_dir)) if cal_dir is not None else {}
    epochs: list[Epoch] = []
    missing: list[str] = []
    for f in disp_files:
        ref, sec = parse_dates(f.name)
        e = Epoch(ref=ref, sec=sec, disp=f)
        if cal_dir is not None:
            cal = cal_index.get(e.tag)
            if cal is None:
                missing.append(e.tag)
                continue
            e = Epoch(ref=ref, sec=sec, disp=f, cal=cal)
        epochs.append(e)
    if missing and not allow_partial:
        msg = (
            f"{len(missing)} epochs have no DISP-CAL product in {cal_dir}"
            f" (first: {missing[:3]}); pass allow_partial to skip them"
        )
        raise FileNotFoundError(msg)
    epochs.sort(key=lambda e: e.sec)
    return epochs


def _read2d(path: Path, key: str) -> np.ndarray:
    with h5py.File(path) as f:
        return np.squeeze(f[key][()])


def read_epoch(
    epoch: Epoch, ref_pixel: tuple[int, int] | None = None
) -> tuple[np.ndarray | None, np.ndarray | None, np.ndarray | None]:
    """Return ``(calibrated, raw, coherence)`` for one epoch (float32, metres).

    ``calibrated`` is ``DISP - calibration`` (None without a CAL product);
    ``raw`` (only with `ref_pixel`) is DISP referenced to that pixel, and
    ``coherence`` its temporal coherence.
    """
    disp = _read2d(epoch.disp, "displacement")
    calibrated = None
    if epoch.cal is not None:
        calibrated = (disp - _read2d(epoch.cal, "calibration")).astype(np.float32)
    raw = coh = None
    if ref_pixel is not None:
        raw = (disp - disp[tuple(ref_pixel)]).astype(np.float32)
        coh = _read2d(epoch.disp, "temporal_coherence").astype(np.float32)
    return calibrated, raw, coh


def apply_calibration(epoch: Epoch) -> np.ndarray:
    """Calibrated displacement ``DISP - calibration`` of one epoch (plan T21.4)."""
    if epoch.cal is None:
        msg = f"epoch {epoch.tag} has no DISP-CAL product"
        raise ValueError(msg)
    calibrated, _, _ = read_epoch(epoch)
    assert calibrated is not None
    return calibrated


def stream_epochs(
    epochs: Sequence[Epoch],
    ref_pixel: tuple[int, int] | None = None,
    workers: int = 4,
) -> Iterator[
    tuple[Epoch, tuple[np.ndarray | None, np.ndarray | None, np.ndarray | None]]
]:
    """Yield ``(epoch, read_epoch(epoch))`` in order, reading ahead in processes.

    ``workers=0`` reads in this process (tests, small stacks).
    """
    if workers <= 0:
        for e in epochs:
            yield e, read_epoch(e, ref_pixel)
        return
    with ProcessPoolExecutor(workers) as pool:
        futs = [pool.submit(read_epoch, e, ref_pixel) for e in epochs[:workers]]
        for i, e in enumerate(epochs):
            res = futs[i].result()
            futs[i] = None  # type: ignore[call-overload]
            if i + workers < len(epochs):
                futs.append(pool.submit(read_epoch, epochs[i + workers], ref_pixel))
            yield e, res


def _solve_normal(
    idx: np.ndarray,
    js: list[int],
    *,
    sxx: np.ndarray,
    sxy: np.ndarray,
    sth: list[np.ndarray],
    shy: list[np.ndarray],
    shh: dict[tuple[int, int], np.ndarray],
) -> np.ndarray:
    """Solve the normal equations in (slope, steps `js`) at pixels `idx`."""
    p = 1 + len(js)
    a = np.empty((idx.size, p, p))
    b = np.empty((idx.size, p))
    a[:, 0, 0] = sxx[idx]
    b[:, 0] = sxy[idx]
    for q, j in enumerate(js, start=1):
        a[:, 0, q] = a[:, q, 0] = sth[j][idx]
        b[:, q] = shy[j][idx]
        for r, m in enumerate(js[q - 1 :], start=q):
            a[:, q, r] = a[:, r, q] = shh[(j, m)][idx]
    try:
        return np.linalg.solve(a, b[..., None])[..., 0]
    except np.linalg.LinAlgError:
        return (np.linalg.pinv(a) @ b[..., None])[..., 0]


class VelocityFit:
    """Streaming per-pixel OLS of chained cumulative displacement against time.

    A block chains onto the one before when its reference date is the
    secondary date of the previous epoch (within `gap_days`); its offset is
    then that epoch's cumulative value. A block that starts anywhere else
    follows a data gap that no pair bridges, so the offset across the gap is
    unknown: it starts a new segment. Each segment gets its own intercept and
    all segments share one slope, so a gap adds no displacement of its own.
    Without a gap the fit is the ordinary single-intercept OLS.

    The returned cumulative is still chained across a gap (offset = last
    cumulative), which is arbitrary there; only the slope accounts for it.

    Buffers are preallocated and updated in place: fresh full-frame
    temporaries every epoch cost more in page faults than the arithmetic.
    The sums of closed segments are allocated at the first gap only.

    `steps` adds one Heaviside column ``H(t - t_k)`` per event (a coseismic
    step at decimal year ``t_k``), for the pixels of its footprint mask
    (``None``: every pixel). ``H`` is 0 or 1, so each step needs only its
    count, ``sum t`` and ``sum y`` after ``t_k`` (and the count within the open
    segment); the product of two steps is the count after the later one. The
    rate and the steps are then solved per pixel, grouped by which steps
    apply. A step with fewer than `min_step_epochs` valid epochs on either side
    is dropped for that pixel (it cannot be told from an intercept).

    The step sums are kept only on the union of the footprint masks (every
    pixel when any mask is ``None``), so a step costs memory in proportion to
    its footprint, not to the frame; pixels outside every footprint get the
    plain slope.
    """

    def __init__(
        self,
        shape: tuple[int, int],
        t0: float,
        gap_days: float = GAP_DAYS,
        steps: Sequence[tuple[float, np.ndarray | None]] = (),
        min_step_epochs: int = 2,
    ) -> None:
        self.t0 = t0
        self.gap = gap_days / DAYS_PER_YEAR
        self.step_t = [float(ts) - t0 for ts, _ in steps]
        self.min_step_epochs = min_step_epochs
        k = len(self.step_t)
        masks = [m for _, m in steps]
        # flat indices of the pixels any step applies to (None: every pixel)
        self.u: np.ndarray | None = None
        if k and all(m is not None for m in masks):
            union = np.zeros(shape, dtype=bool)
            for m in masks:
                union |= np.asarray(m, dtype=bool)
            self.u = np.flatnonzero(union)
        size_u = int(np.prod(shape)) if self.u is None else self.u.size
        # each step's mask on those pixels (None: all of them)
        self.step_mask = [
            None if m is None else self._u(np.asarray(m, dtype=bool)) for m in masks
        ]
        # per step, on those pixels: valid epochs after t_k (whole stack, open
        # segment), and sum t, sum y after t_k
        self.hn, self.hn_seg, self.ht, self.hy = (
            [np.zeros(size_u) for _ in range(k)] for _ in range(4)
        )
        # closed segments, per step: sum(st*hn/n), sum(hn*sy/n);
        # per pair of steps: sum(hn_j*hn_l/n)
        self.c_th: list[np.ndarray] | None = None
        self.c_hy: list[np.ndarray] | None = None
        self.c_hh: dict[tuple[int, int], np.ndarray] | None = None
        # open segment: n, st, sy; whole stack: st2, sty
        self.n, self.st, self.st2, self.sy, self.sty = (
            np.zeros(shape) for _ in range(5)
        )
        # closed segments: epochs and the centring terms sum(st^2/n), sum(st*sy/n)
        self.n_closed = self.cxx = self.cxy = None
        self.offset, self.cum, self.tmp = (np.zeros(shape) for _ in range(3))
        self.ok = np.zeros(shape, dtype=bool)
        self.block: object = None
        self.last_t: float | None = None
        self.segments = 0
        self.gaps: list[tuple[float, float]] = []
        self.epochs = 0
        # the last joint solve, keyed (min_epochs, epochs): velocity_mm_yr and
        # steps_mm both read it
        self._solved: tuple[tuple[int, int], tuple[np.ndarray, np.ndarray]] | None = (
            None
        )

    def add(
        self,
        block_key: object,
        t: float,
        disp_m: np.ndarray,
        mask: np.ndarray,
        ref_t: float | None = None,
    ) -> np.ndarray:
        """Add an epoch of block `block_key` (its reference date); return cumulative.

        `ref_t` is the block's reference date as a decimal year; when omitted
        it is taken from a ``datetime`` `block_key`. Without either, blocks
        always chain (no gap detection).
        """
        if block_key != self.block:
            if ref_t is None and isinstance(block_key, datetime):
                ref_t = decimal_year(block_key)
            if self.block is None:
                self.segments = 1
            else:
                np.copyto(
                    self.offset, self.cum
                )  # last cumulative of the previous block
                last = self.last_t
                if (
                    ref_t is not None
                    and last is not None
                    and abs(ref_t - last) > self.gap
                ):
                    self._close_segment()
                    self.gaps.append((last, ref_t))
            self.block = block_key
        np.add(self.offset, disp_m, out=self.cum)
        np.isfinite(self.cum, out=self.ok)
        np.logical_and(self.ok, mask, out=self.ok)
        tt = t - self.t0
        np.add(self.n, 1.0, out=self.n, where=self.ok)
        np.add(self.st, tt, out=self.st, where=self.ok)
        np.add(self.st2, tt * tt, out=self.st2, where=self.ok)
        np.add(self.sy, self.cum, out=self.sy, where=self.ok)
        np.multiply(self.cum, tt, out=self.tmp)
        np.add(self.sty, self.tmp, out=self.sty, where=self.ok)
        if any(tt >= ts for ts in self.step_t):
            ok, cum = self._u(self.ok), self._u(self.cum)
            for j, ts in enumerate(self.step_t):
                if tt >= ts:
                    np.add(self.hn[j], 1.0, out=self.hn[j], where=ok)
                    np.add(self.hn_seg[j], 1.0, out=self.hn_seg[j], where=ok)
                    np.add(self.ht[j], tt, out=self.ht[j], where=ok)
                    np.add(self.hy[j], cum, out=self.hy[j], where=ok)
        self.last_t = t
        self.epochs += 1
        return self.cum

    def _u(self, a: np.ndarray) -> np.ndarray:
        """Return `a` on the step pixels, flat (a view when steps cover every pixel)."""
        flat = a.reshape(-1)
        return flat if self.u is None else flat[self.u]

    def _centring(self) -> tuple[np.ndarray, np.ndarray]:
        """``st^2/n`` and ``st*sy/n`` of the open segment (0 where it is empty)."""
        has = self.n > 0
        xx = np.divide(self.st * self.st, self.n, out=np.zeros_like(self.n), where=has)
        xy = np.divide(self.st * self.sy, self.n, out=np.zeros_like(self.n), where=has)
        return xx, xy

    def _close_segment(self) -> None:
        if self.cxx is None:
            self.n_closed, self.cxx, self.cxy = (
                np.zeros_like(self.n) for _ in range(3)
            )
        xx, xy = self._centring()
        self.cxx += xx
        self.cxy += xy
        if self.step_t:
            k = len(self.step_t)
            if self.c_th is None:
                self.c_th = [np.zeros_like(self.hn[0]) for _ in range(k)]
                self.c_hy = [np.zeros_like(self.hn[0]) for _ in range(k)]
                self.c_hh = {
                    (j, m): np.zeros_like(self.hn[0])
                    for j in range(k)
                    for m in range(j, k)
                }
            inv = self._u(self._inv_n())
            st, sy = self._u(self.st), self._u(self.sy)
            assert self.c_hy is not None and self.c_hh is not None
            for j in range(k):
                self.c_th[j] += st * self.hn_seg[j] * inv
                self.c_hy[j] += self.hn_seg[j] * sy * inv
                for m in range(j, k):
                    self.c_hh[(j, m)] += self.hn_seg[j] * self.hn_seg[m] * inv
            for a in self.hn_seg:
                a.fill(0.0)
        self.n_closed += self.n
        for a in (self.n, self.st, self.sy):
            a.fill(0.0)
        self.segments += 1

    def _inv_n(self) -> np.ndarray:
        """``1/n`` of the open segment (0 where it is empty)."""
        has = self.n > 0
        return np.divide(1.0, self.n, out=np.zeros_like(self.n), where=has)

    def velocity_mm_yr(
        self, min_epochs: int = 5, with_steps: bool = True
    ) -> np.ndarray:
        """OLS slope in mm/yr, with one intercept per segment.

        NaN with fewer than `min_epochs` valid epochs or no spread in time
        within the segments. With `steps`, the slope is fitted jointly with
        the steps (`steps_mm`); ``with_steps=False`` gives the slope without
        them, the same as a fit made without `steps`, from the same sums.
        """
        if self.step_t and with_steps:
            return self._solve(min_epochs)[0]
        xx, xy = self._centring()
        n = self.n
        if self.cxx is not None:
            xx += self.cxx
            xy += self.cxy
            n = n + self.n_closed
        den = self.st2 - xx
        good = (n >= min_epochs) & (den > 1e-10)
        v = np.full(self.n.shape, np.nan)
        v[good] = (self.sty[good] - xy[good]) / den[good]
        return (v * 1000.0).astype(np.float32)

    def steps_mm(self, min_epochs: int = 5) -> np.ndarray:
        """Fitted steps in mm, ``(n_steps, *shape)``; NaN where one does not apply."""
        if not self.step_t:
            return np.full((0, *self.n.shape), np.nan, dtype=np.float32)
        return self._solve(min_epochs)[1]

    def _solve(self, min_epochs: int) -> tuple[np.ndarray, np.ndarray]:
        """`_solve_steps`, once per `min_epochs` and set of epochs."""
        key = (min_epochs, self.epochs)
        if self._solved is None or self._solved[0] != key:
            self._solved = (key, self._solve_steps(min_epochs))
        return self._solved[1]

    def _solve_steps(
        self, min_epochs: int, chunk: int = 1_000_000
    ) -> tuple[np.ndarray, np.ndarray]:
        """Slope (mm/yr) and steps (mm), with the segment intercepts eliminated.

        Every sum is centred within its segment (``sum a*b - sum_seg Sa*Sb/n``),
        which removes one intercept per segment; the remaining normal
        equations in (slope, active steps) are solved per pixel.
        """
        k = len(self.step_t)
        inv = self._inv_n()
        n_tot = self.n + (self.n_closed if self.n_closed is not None else 0.0)
        cxx = self.cxx if self.cxx is not None else 0.0
        cxy = self.cxy if self.cxy is not None else 0.0
        sxx = self.st2 - (self.st * self.st * inv + cxx)
        sxy = self.sty - (self.st * self.sy * inv + cxy)
        good = (n_tot >= min_epochs) & (sxx > 1e-10)
        # the plain slope; overwritten below where a step applies
        v = np.full(self.n.shape, np.nan)
        v[good] = sxy[good] / sxx[good]
        steps = np.full((k, *self.n.shape), np.nan, dtype=np.float32)
        del cxx, cxy

        # everything below is on the step pixels only (flat)
        u = self.u if self.u is not None else np.arange(self.n.size)
        inv, n_tot, st, sy = (self._u(a) for a in (inv, n_tot, self.st, self.sy))
        sxx, sxy, good = self._u(sxx), self._u(sxy), self._u(good)

        def shh(j: int, m: int) -> np.ndarray:
            later = j if self.step_t[j] >= self.step_t[m] else m
            c = self.c_hh[(min(j, m), max(j, m))] if self.c_hh is not None else 0.0
            return self.hn[later] - (self.hn_seg[j] * self.hn_seg[m] * inv + c)

        sth, shy, active = [], [], []
        for j in range(k):
            c_th = self.c_th[j] if self.c_th is not None else 0.0
            c_hy = self.c_hy[j] if self.c_hy is not None else 0.0
            sth.append(self.ht[j] - (st * self.hn_seg[j] * inv + c_th))
            shy.append(self.hy[j] - (self.hn_seg[j] * sy * inv + c_hy))
            ok = (self.hn[j] >= self.min_step_epochs) & (
                n_tot - self.hn[j] >= self.min_step_epochs
            )
            # within-segment variance of H: ~0 when the step falls in a gap that
            # no pair bridges (each segment on one side: H is its intercept)
            ok &= shh(j, j) >= 0.9
            if self.step_mask[j] is not None:
                ok &= self.step_mask[j]
            active.append(ok)

        code = np.zeros(u.size, dtype=np.int64)
        for j, a in enumerate(active):
            code |= (a & good).astype(np.int64) << j
        cols = {}
        v_flat, s_flat = v.reshape(-1), steps.reshape(k, -1)
        for c in np.unique(code[good]):
            if c == 0:  # no step applies: the plain slope above
                continue
            js = [j for j in range(k) if (int(c) >> j) & 1]
            idx_all = np.flatnonzero(good & (code == c))
            for lo in range(0, idx_all.size, chunk):
                idx = idx_all[lo : lo + chunk]
                for key in ((j, m) for q, j in enumerate(js) for m in js[q:]):
                    if key not in cols:
                        cols[key] = shh(*key)
                x = _solve_normal(idx, js, sxx=sxx, sxy=sxy, sth=sth, shy=shy, shh=cols)
                v_flat[u[idx]] = x[:, 0]
                for q, j in enumerate(js, start=1):
                    s_flat[j, u[idx]] = x[:, q] * 1000.0
        return (v * 1000.0).astype(np.float32), steps
