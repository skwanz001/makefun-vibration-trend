#!/usr/bin/env python3
"""Vibration trend classification and onset estimation.

Reads irregularly sampled vibration series (JSON lines with "timestamps" and
"values") from MAKEFUN_INPUT_DIR and writes {"label", "onset_time"} JSON
lines to MAKEFUN_OUTPUT_DIR, one per input stem.

Method (log10 amplitude space; changes are multiplicative):
  1. Remove isolated glitches (a reading far from both neighbouring
     medians while the two sides agree, so change points survive).
  2. Binary-segment the log series into piecewise-constant stretches.
  3. Type stretches as floor (inactive low readings) vs active. For this
     test, adjacent stretches within 0.8 dex are merged into runs first,
     so a floor stretch the segmenter split into several levels is still
     recognised as one floor run; a run >=0.85 dex below its neighbours
     is floor.
  4. Apply the insufficient-data rules A/B on the active readings.
  5. Keep the high operating level: a reading counts as high when it is
     within 0.35 dex below a rolling upper median, which removes the low
     operating level / interleaved floor readings that would otherwise
     make a rolling median flip between levels.
  6. Track the operating level as a time-based rolling median (+/-3 days)
     of the high readings on a decimated grid, and compare it with a
     trailing 14-day baseline, so a slowly wandering baseline cannot
     trigger a departure.
  7. Find the first clear upward departure. Around it, measure the peak,
     where the level drops back, and the level it settles at: a drop back
     to the pre-change level is a spike, a settlement on a higher plateau
     is a step (a brief overshoot is part of a step), and a level that
     keeps climbing is a sustained rise.
  8. Onset is the midpoint of the two high readings bracketing the first
     elevated reading (the reference convention), found by scanning
     forward from just before the departure for the first reading that is
     itself elevated with the readings after it staying elevated.
  9. A tail-only departure with 2-5 elevated readings is rule C
     (insufficient_data), unless it is a return to an earlier high
     regime or a lone glitch.

Standard library only. Deterministic: the same input always yields the
same output bytes.
"""

import bisect
import json
import math
import os
import sys

# --- tunables (dex = log10 units) -------------------------------------------
FLOOR_DROP = 0.85      # a run this far below its neighbours is floor
FLOOR_MERGE = 0.8      # merge tolerance for runs used only in floor typing
SHIFT_MIN = 0.05       # departure above the trailing baseline
CONFIRM_SHIFT = 0.08   # end-vs-pre level shift needed to confirm a change
GLITCH_DROP = 0.9      # isolated reading this far from both sides = glitch
WALK_EPS = 0.04        # onset scan: reading counts elevated above its local pre-level
ONSET_CONFIRM = 0.05  # forward median must clear the local pre by this
WALK_CONFIRM = 0.02    # follow-up readings only need to stay slightly up
HIGH_GAP = 0.35        # a reading this far below the upper median is low
SPIKE_MIN_READINGS = 5
SPIKE_MIN_DAYS = 2.0
SPIKE_MIN_PEAK = 0.12  # spike peak must clear the baseline by this much
DROP_DEX = 0.12        # a fall this far below the peak ends an elevation
RISE_QUARTER_GAP = 0.12
MIN_ACTIVE = 15
MIN_SPAN_DAYS = 14.0
CONFIRM_READINGS = 7
CONFIRM_SPAN_DAYS = 14.0
RULE_C_MAX_READINGS = 5
RULE_C_MAX_DAYS = 7.0
TAIL_ELEV = 0.15       # tail reading counts elevated above the baseline
LEVEL_HALF_DAYS = 3.0  # half-width of the rolling-median time window
TRAIL_DAYS = 14.0      # trailing baseline window in days
GRID_MAX = 400         # most grid points the level series is evaluated at


def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    if n % 2:
        return s[m]
    return 0.5 * (s[m - 1] + s[m])


def log10(x):
    return math.log10(x) if x > 0 else -30.0


# --- glitches ----------------------------------------------------------------
def glitch_mask(L):
    """True where reading i is an isolated deviant.

    A glitch deviates by >GLITCH_DROP from the median of the 5 readings on
    each side, while the two sides agree with each other (so a real change
    point is never flagged).
    """
    n = len(L)
    bad = [False] * n
    for i in range(n):
        before = L[max(0, i - 5):i]
        after = L[i + 1:min(n, i + 6)]
        if len(before) < 2 or len(after) < 2:
            continue
        mb = median(before)
        ma = median(after)
        if abs(mb - ma) > 0.4:
            continue
        if abs(L[i] - mb) > GLITCH_DROP and abs(L[i] - ma) > GLITCH_DROP:
            bad[i] = True
    return bad


# --- binary segmentation ------------------------------------------------------
def segment(L, min_size=4, penalty_scale=8.0):
    """Binary segmentation of L into piecewise-constant stretches.

    Returns a list of (start, end) index pairs over L (end exclusive).
    Mean-based L2 cost with prefix sums; a split needs a gain above a
    BIC-like penalty driven by a robust noise estimate (25th percentile
    of successive differences, so alternating operating levels do not
    inflate the noise scale).
    """
    n = len(L)
    if n < 2 * min_size:
        return [(0, n)] if n else []
    diffs = sorted(abs(L[i + 1] - L[i]) for i in range(n - 1))
    mad = diffs[len(diffs) // 4] if diffs else 0.0
    sigma = max(mad / 0.954, 0.005)
    pen = penalty_scale * sigma * sigma * math.log(max(n, 3))
    ps = [0.0] * (n + 1)
    ps2 = [0.0] * (n + 1)
    for i, x in enumerate(L):
        ps[i + 1] = ps[i] + x
        ps2[i + 1] = ps2[i] + x * x

    def sse(a, b):
        m = b - a
        if m <= 0:
            return 0.0
        s = ps[b] - ps[a]
        return (ps2[b] - ps2[a]) - s * s / m

    def best_split(a, b):
        if b - a < 2 * min_size:
            return None
        base = sse(a, b)
        stride = 1
        if b - a > 2000:
            stride = max(1, (b - a) // 200)
        best = None
        best_gain = pen
        k = a + min_size
        while k <= b - min_size:
            gain = base - sse(a, k) - sse(k, b)
            if gain > best_gain:
                best_gain = gain
                best = k
            k += stride
        if best is None:
            return None
        if stride > 1:
            lo = max(a + min_size, best - stride)
            hi = min(b - min_size, best + stride)
            for k in range(lo, hi + 1):
                gain = base - sse(a, k) - sse(k, b)
                if gain > best_gain:
                    best_gain = gain
                    best = k
        return best

    segs = []
    stack = [(0, n)]
    while stack:
        a, b = stack.pop()
        k = best_split(a, b)
        if k is None:
            segs.append((a, b))
        else:
            stack.append((a, k))
            stack.append((k, b))
    segs.sort()
    return segs


def merge_segments(segs, L, tol=0.05):
    """Merge adjacent segments whose levels differ by less than tol dex."""
    if not segs:
        return segs
    out = [segs[0]]
    for a, b in segs[1:]:
        pa, pb = out[-1]
        if abs(median(L[pa:pb]) - median(L[a:b])) < tol:
            out[-1] = (pa, b)
        else:
            out.append((a, b))
    return out


# --- floor typing ---------------------------------------------------------------
def floor_flags(segs, L):
    """Mark segments that are inactive floor stretches.

    A stretch is floor when its level sits >=FLOOR_DROP below the levels
    around it: below both neighbours (interior), below the single neighbour
    at an end, with the end check also looking two segments back so a
    spike's recovery (which returns near the pre-spike level) is never
    mistaken for floor.
    """
    levels = [median(L[a:b]) for a, b in segs]
    k = len(segs)
    is_floor = [False] * k
    for i in range(k):
        if i == 0:
            if k > 1 and levels[0] <= levels[1] - FLOOR_DROP:
                is_floor[0] = True
        elif i == k - 1:
            ref = levels[i - 1]
            if i >= 2:
                ref = max(levels[i - 1], levels[i - 2])
            if levels[i] <= ref - FLOOR_DROP:
                is_floor[i] = True
        else:
            if (levels[i] <= levels[i - 1] - FLOOR_DROP
                    and levels[i] <= levels[i + 1] - FLOOR_DROP):
                is_floor[i] = True
    return is_floor


# --- level series ---------------------------------------------------------------
def upper_median_level(L, w=9):
    """Rolling upper median: median of the largest half of each window.

    Stays on the high operating level when the series alternates between
    two levels. A centred window is used (a backward-looking one was
    tried: it keeps the last baseline readings before a step, but it
    drops the recovery readings after a large spike for too long and
    costs a spike case on the synthetic set).
    """
    n = len(L)
    h = w // 2
    top = w // 2 + 1
    out = [0.0] * n
    for i in range(n):
        win = sorted(L[max(0, i - h):min(n, i + h + 1)])
        out[i] = median(win[-top:])
    return out


def level_grid(ta, La):
    """Operating level on a decimated grid: time-based rolling median.

    For each grid point, the median of the readings within +/-3 days,
    expanded until at least 11 readings are in the window (a shorter
    window makes the median jump as readings enter and leave it) and
    capped at the 41 readings nearest the grid point. Returns (grid
    times, levels, grid reading indices).
    """
    na = len(ta)
    step = max(1, na // GRID_MAX)
    idx = list(range(0, na, step))
    if idx[-1] != na - 1:
        idx.append(na - 1)
    tg = []
    Sg = []
    for i in idx:
        lo = bisect.bisect_left(ta, ta[i] - LEVEL_HALF_DAYS)
        hi = bisect.bisect_right(ta, ta[i] + LEVEL_HALF_DAYS) - 1
        # widen to at least 11 readings so the median is stable, but
        # never further than seven days from the grid point: widening
        # across a gap would pull recovery readings into a spike
        # window and dilute the spike out of the level series.
        while hi - lo + 1 < 11 and (lo > 0 or hi < na - 1):
            if lo > 0 and ta[i] - ta[lo - 1] <= 7.0:
                lo -= 1
            elif hi < na - 1 and ta[hi + 1] - ta[i] <= 7.0:
                hi += 1
            else:
                break
        cnt = hi - lo + 1
        if cnt > 41:
            # cap at the 41 readings nearest the grid point
            lo = max(0, i - 20)
            hi = min(na - 1, i + 20)
        vals = La[lo:hi + 1]
        tg.append(ta[i])
        Sg.append(median(vals))
    return tg, Sg, idx


def robust_slope(t, L):
    """Least-squares slope of log values vs time."""
    n = len(t)
    if n < 3:
        return 0.0
    mt = sum(t) / n
    ml = sum(L) / n
    num = sum((t[i] - mt) * (L[i] - ml) for i in range(n))
    den = sum((t[i] - mt) ** 2 for i in range(n))
    if den <= 0:
        return 0.0
    return num / den


# --- main classification --------------------------------------------------------
def solve_case(t, v):
    n = len(t)
    if n == 0:
        return ("insufficient_data", None)
    L = [log10(x) for x in v]

    bad = glitch_mask(L)
    keep = [i for i in range(n) if not bad[i]]
    if not keep:
        return ("insufficient_data", None)
    Lk = [L[i] for i in keep]
    tk = [t[i] for i in keep]

    segs = merge_segments(segment(Lk), Lk)
    # floor typing on runs merged with FLOOR_MERGE, mapped back to fine ones
    runs = merge_segments(segs, Lk, tol=FLOOR_MERGE)
    run_floor = floor_flags(runs, Lk)
    is_floor = [False] * len(segs)
    ci = 0
    for si, (a, b) in enumerate(segs):
        while ci + 1 < len(runs) and runs[ci + 1][0] <= a:
            ci += 1
        is_floor[si] = run_floor[ci]

    active_idx = []
    for si, (a, b) in enumerate(segs):
        if not is_floor[si]:
            active_idx.extend(range(a, b))
    active_idx.sort()

    # rule A / B on the full active timestamps: non-floor readings, with
    # glitches during active periods counted as active timestamps.
    active_times = _active_times(t, bad, keep, segs, is_floor)
    if len(active_times) < MIN_ACTIVE:
        return ("insufficient_data", None)
    if active_times[-1] - active_times[0] < MIN_SPAN_DAYS:
        return ("insufficient_data", None)
    if not active_idx:
        return ("insufficient_data", None)

    ta = [tk[i] for i in active_idx]
    La = [Lk[i] for i in active_idx]
    na = len(ta)

    # high operating level: drop readings far below the rolling upper median
    H = upper_median_level(La, 9)
    hi = [i for i in range(na) if La[i] > H[i] - HIGH_GAP]
    if len(hi) >= MIN_ACTIVE:
        th = [ta[i] for i in hi]
        Lh = [La[i] for i in hi]
    else:
        th, Lh = ta, La
    nh = len(th)

    tg, Sg, gidx = level_grid(th, Lh)
    ng = len(tg)
    base = median(Sg[:max(3, ng // 4)])

    # segments of the high series with their levels. A segment level
    # averages a whole stretch, so a brief dip inside a segment cannot
    # drag it down the way a median of the preceding readings can.
    hsegs = merge_segments(segment(Lh), Lh)
    hseg_start = [th[a] for (a, b) in hsegs]
    hseg_level = []
    for (a, b) in hsegs:
        hseg_level.append(sum(Lh[a:b]) / (b - a))

    # rule C first: an elevation confined to the last few readings is
    # insufficient_data, however the departure search would read it.
    # _tail_or_none only claims that case (2-5 elevated tail readings);
    # anything else falls through to the departure search below.
    tail = _tail_or_none(th, Lh, base, active_times)
    if tail[0] == "insufficient_data":
        return tail

    dep, dep_trail = _find_departure(tg, Sg, 0)
    while dep is not None:
        dep_idx = gidx[dep]
        # pre-change level: the trailing baseline at the departure. It
        # tracks the wandering baseline, unlike a fixed early window.
        pre = dep_trail
        # peak grid point in the next 10 grid points
        pk = dep
        for g in range(dep, min(ng, dep + 10)):
            if Sg[g] > Sg[pk]:
                pk = g
        peak = Sg[pk]
        drop = None
        for g in range(pk + 1, ng):
            if Sg[g] < peak - DROP_DEX:
                drop = g
                break
        post_n = nh - dep_idx
        post_span = th[-1] - th[dep_idx]
        if drop is None:
            if post_n < 6:
                return _tail_or_none(th, Lh, base, active_times)
            end_level = median(Sg[int(ng * 0.85):])
            if end_level - pre < CONFIRM_SHIFT:
                dep, dep_trail = _find_departure(tg, Sg, dep + 1)
                continue
            # A genuine persistent change is either abrupt (the level
            # jumps within three days of the departure, as a step does)
            # or large (the end level is far above the pre level, as a
            # rise is). A slow wandering excursion that merely drifts
            # up and stays is neither, so it is not a change.
            jump = None
            for g in range(dep, ng):
                if tg[g] > tg[dep] + 3.0:
                    break
                jump = Sg[g] if jump is None else max(jump, Sg[g])
            before = None
            for g in range(dep, -1, -1):
                if tg[dep] - tg[g] > 3.0:
                    break
                before = Sg[g] if before is None else min(before, Sg[g])
            abrupt = (jump is not None and before is not None
                      and jump - before >= 0.05)
            # A slow rise that keeps rising to the end totals only
            # 0.10-0.14 dex and is neither abrupt nor "large" at 0.15,
            # so the large-total bar is 0.10 here: a wandering excursion
            # that merely drifts up and stays is still rejected by the
            # departure search itself, and the 0.15 bar stays in the
            # short-span confirmability check below.
            if not abrupt and end_level - pre < 0.10:
                dep, dep_trail = _find_departure(tg, Sg, dep + 1)
                continue
            if post_span < CONFIRM_SPAN_DAYS and post_n < CONFIRM_READINGS:
                if end_level - pre < 0.15:
                    return _tail_or_none(th, Lh, base, active_times)
            onset = _find_onset(th, Lh, dep_idx, hseg_start, hseg_level, active_times)
            if _is_rise(tg, Sg, dep):
                return ("sustained_rise", onset)
            return ("step_stable", onset)
        drop_idx = gidx[drop]
        elev = [i for i in range(dep_idx, drop_idx) if Lh[i] > pre + WALK_EPS]
        elev_n = len(elev)
        elev_span = th[elev[-1]] - th[elev[0]] if elev else 0.0
        rec_level = median(Lh[drop_idx:min(nh, drop_idx + 10)])
        if abs(rec_level - pre) <= DROP_DEX:
            if (elev_n >= SPIKE_MIN_READINGS and elev_span >= SPIKE_MIN_DAYS
                    and peak - base >= SPIKE_MIN_PEAK
                    and post_n >= CONFIRM_READINGS
                    and post_span >= CONFIRM_SPAN_DAYS):
                return ("spike_recovery", _find_onset(th, Lh, dep_idx, hseg_start, hseg_level, active_times))
            dep, dep_trail = _find_departure(tg, Sg, drop)
            continue
        if post_n < 6:
            return _tail_or_none(th, Lh, base, active_times)
        end_level = median(Sg[int(ng * 0.85):])
        if end_level - pre < CONFIRM_SHIFT:
            dep, dep_trail = _find_departure(tg, Sg, drop)
            continue
        onset = _find_onset(th, Lh, dep_idx, hseg_start, hseg_level, active_times)
        if _is_rise(tg, Sg, dep):
            return ("sustained_rise", onset)
        return ("step_stable", onset)

    return _tail_or_none(th, Lh, base, active_times)


def _find_departure(tg, Sg, start):
    """First grid point whose level clearly exceeds its trailing
    14-day baseline. A genuine change needs at least six readings
    spanning ten days before onset, so no departure is tested within
    the first seven days or before ten grid points (the early trailing
    baseline is meaningless there). The departure must be confirmed by
    at least one of the next two grid points so a single noisy grid
    point is not enough (except at the very last grid point, where a
    later confirmation is impossible and the post-onset confirmability
    check downstream rejects it anyway).
    Returns (grid index, trailing baseline) or (None, None).
    """
    ng = len(tg)
    for g in range(start, ng):
        if tg[g] - tg[0] < 7.0 or g < 10:
            continue
        lo = g
        while lo > 0 and tg[g] - tg[lo - 1] <= TRAIL_DAYS and g - lo < 30:
            lo -= 1
        if g - lo < 10:
            lo = max(0, g - 10)
        trail = median(Sg[lo:g])
        if Sg[g] - trail >= SHIFT_MIN:
            confirm = False
            for h in (g + 1, g + 2):
                if h < ng:
                    lo2 = h
                    while lo2 > 0 and tg[h] - tg[lo2 - 1] <= TRAIL_DAYS and h - lo2 < 30:
                        lo2 -= 1
                    if h - lo2 < 10:
                        lo2 = max(0, h - 10)
                    if Sg[h] - median(Sg[lo2:h]) >= SHIFT_MIN:
                        confirm = True
                        break
            if confirm or g + 1 >= ng:
                return g, trail
    return None, None


def _active_times(t, bad, keep, segs, is_floor):
    """Active timestamps: non-floor readings; a glitch counts when it sits
    in an active stretch (at least one neighbouring kept reading is in a
    non-floor segment)."""
    n = len(t)
    keep_set = set(keep)
    seg_of_pos = {}
    for si, (a, b) in enumerate(segs):
        for p in range(a, b):
            seg_of_pos[p] = is_floor[si]
    pos_of = {idx: p for p, idx in enumerate(keep)}
    out = []
    for i in range(n):
        if i in keep_set:
            if not seg_of_pos[pos_of[i]]:
                out.append(t[i])
        else:
            lo = hi = None
            for j in range(i - 1, -1, -1):
                if j in keep_set:
                    lo = seg_of_pos[pos_of[j]]
                    break
            for j in range(i + 1, n):
                if j in keep_set:
                    hi = seg_of_pos[pos_of[j]]
                    break
            if lo is False or hi is False:
                out.append(t[i])
    return out


def _find_onset(th, Lh, dep_idx, seg_start, seg_level, active_times=None):
    """Onset = midpoint of the two active readings bracketing the first
    genuinely elevated reading. The midpoint is taken on the full
    active timestamps (active_times, glitches included) when given,
    because the reference onset is the midpoint of the adjacent active
    readings bracketing the true onset, and the high series drops low
    readings that widen the bracketing pair. A candidate must clear
    three bars against the level just before it, which is the level of
    the segment containing the preceding reading (a segment level
    averages a whole stretch, so a brief dip cannot drag it down):
    the reading itself is up, the next three readings stay up, and the
    median of the readings 1-4 days after it is at least ONSET_CONFIRM
    dex higher. The forward window is time-based so it cannot reach
    into a later real change and certify a noise reading just before
    it. No candidate is tested within the first fourteen days: a
    confirmed change needs six readings spanning ten days before onset,
    and the pre-change level has no reliable estimate there. The scan
    runs from 25 readings before the departure to 45 days after it, so
    a departure found early by the wandering can still yield the true,
    later onset."""
    nh = len(th)
    lo = max(0, dep_idx - 25)
    hi_time = th[dep_idx] + 45.0
    for f in range(lo, nh):
        if th[f] > hi_time:
            break
        if th[f] - th[0] < 14.0:
            continue
        # a confirmed change needs at least six readings strictly
        # before onset, counted on the full active timestamps
        if active_times:
            if bisect.bisect_left(active_times, th[f]) < 6:
                continue
        elif f < 6:
            continue
        if f == 0 or not seg_start:
            local_pre = seg_level[0] if seg_level else Lh[0]
            upper_pre = local_pre
        else:
            s = bisect.bisect_right(seg_start, th[f - 1]) - 1
            local_pre = seg_level[max(0, s)]
            # upper envelope of the pre-change level: the highest
            # segment level in the three weeks before the candidate. A
            # forward level must clear this, not just the level of the
            # segment the candidate follows, or a swing of the baseline
            # oscillation out of a dip is certified as an onset.
            a = bisect.bisect_right(seg_start, th[f] - 21.0) - 1
            upper_pre = max(seg_level[max(0, a):max(0, s) + 1])
        if Lh[f] <= local_pre + WALK_EPS:
            continue
        if median(Lh[f:f + 3]) <= local_pre + WALK_CONFIRM:
            continue
        # forward level: median of the readings 1-4 days after the
        # candidate; in a sparse stretch that window can hold fewer
        # than three readings, so it widens to 1-7 days, then to the
        # next three readings by count. The window is time-based so it
        # cannot reach into a later real change and certify a noise
        # reading just before it.
        fwd = None
        for lo_d, hi_d in ((1.0, 4.0), (1.0, 7.0)):
            a2 = bisect.bisect_left(th, th[f] + lo_d)
            b2 = bisect.bisect_right(th, th[f] + hi_d)
            vals = Lh[a2:b2]
            if len(vals) >= 3:
                fwd = median(vals)
                break
        if fwd is None and nh - f - 1 >= 3:
            fwd = median(Lh[f + 1:f + 4])
        if fwd is None or fwd - upper_pre < ONSET_CONFIRM:
            continue
        if f == 0:
            return round(th[0], 4)
        # midpoint of the adjacent active readings bracketing the
        # candidate, not of the adjacent high readings: the high
        # series drops low readings that widen the pair
        if active_times:
            ai = bisect.bisect_left(active_times, th[f])
            if ai <= 0:
                return round(th[0], 4)
            return round(0.5 * (active_times[ai - 1] + th[f]), 4)
        return round(0.5 * (th[f - 1] + th[f]), 4)
    if dep_idx > 0:
        if active_times:
            ai = bisect.bisect_left(active_times, th[dep_idx])
            if ai > 0:
                return round(0.5 * (active_times[ai - 1] + th[dep_idx]), 4)
        return round(0.5 * (th[dep_idx - 1] + th[dep_idx]), 4)
    return round(th[0], 4)


def _is_rise(tg, Sg, dep):
    """True when the level keeps rising after the onset (sustained_rise)
    rather than settling on a plateau (step_stable). Works on the level
    grid."""
    ng = len(tg)
    if ng - dep < 4:
        return False
    span = tg[-1] - tg[dep]
    if span <= 0:
        return False
    final_level = median(Sg[int(ng * 0.85):])
    # (a) level a quarter of the way through the post-onset span is still
    # well below the final level
    qvals = [Sg[g] for g in range(dep, ng)
             if tg[dep] + 0.2 * span <= tg[g] <= tg[dep] + 0.3 * span]
    if qvals and final_level - median(qvals) > RISE_QUARTER_GAP:
        return True
    # (b) the level is still climbing in the last 30% of the span
    t30 = tg[-1] - 0.3 * span
    idx = [g for g in range(dep, ng) if tg[g] >= t30]
    if len(idx) >= 4:
        sl = robust_slope([tg[g] for g in idx], [Sg[g] for g in idx])
        if sl > 0 and sl * (tg[-1] - tg[idx[0]]) > 0.08:
            return True
    # (c) it takes most of the post-onset span to settle near the final level
    settle = None
    for g in range(dep, ng):
        if abs(Sg[g] - final_level) <= 0.08:
            settle = tg[g]
            break
    if settle is not None and settle - tg[dep] > 0.35 * span:
        return True
    return False


def _tail_or_none(ta, La, base, active_times=None):
    """No confirmed change found. Check rule C: a clear upward departure
    confined to the last 2-5 elevated readings is insufficient_data,
    unless it is a return to an earlier high regime or a lone glitch.
    The time span is measured on the full active timestamps
    (active_times, glitches included) when given."""
    na = len(ta)
    k = 0
    plain = 0  # consecutive non-elevated readings seen
    i = na - 1
    first_elev = None  # earliest elevated reading in the tail (time order)
    while i >= 0:
        if La[i] - base >= TAIL_ELEV:
            k += 1
            plain = 0
            first_elev = i  # scan runs backwards, so the last one seen is earliest
        else:
            plain += 1
            if plain >= 2:
                break
        i -= 1
    if k <= 1:
        return ("no_change", None)
    # return to an earlier high regime? compare with the high level seen
    # in the first half of the series
    half = max(3, na // 2)
    early_high = sorted(La[:half])[min(int(0.75 * half), half - 1)]
    if abs(median(La[na - k:]) - early_high) <= 0.12:
        return ("no_change", None)
    if k <= RULE_C_MAX_READINGS:
        # Rule C needs the tail span under 7 days. The span is measured
        # on the full active timestamps (glitches included): last active
        # minus the midpoint of the last pre-departure active reading
        # and the first elevated tail reading. A longer tail is not
        # rule C; return no_change so the departure search can still
        # find an earlier confirmed change.
        if first_elev is None or first_elev == 0:
            return ("insufficient_data", None)
        if active_times:
            ai = bisect.bisect_left(active_times, ta[first_elev])
            if ai <= 0:
                return ("insufficient_data", None)
            mid = 0.5 * (active_times[ai - 1] + ta[first_elev])
            last_active = active_times[-1]
        else:
            mid = 0.5 * (ta[first_elev - 1] + ta[first_elev])
            last_active = ta[-1]
        if last_active - mid < RULE_C_MAX_DAYS:
            return ("insufficient_data", None)
        return ("no_change", None)
    return ("no_change", None)


def solve_file(path):
    with open(path, "r", encoding="utf-8") as f:
        data = json.load(f)
    t = [float(x) for x in data["timestamps"]]
    v = [float(x) for x in data["values"]]
    if len(t) != len(v):
        m = min(len(t), len(v))
        t, v = t[:m], v[:m]
    label, onset = solve_case(t, v)
    return {"label": label, "onset_time": onset}


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    names = sorted(fn for fn in os.listdir(in_dir) if fn.endswith(".in"))
    for fn in names:
        stem = fn[:-3]
        try:
            ans = solve_file(os.path.join(in_dir, fn))
        except Exception:
            import traceback
            traceback.print_exc(file=sys.stderr)
            # A crash means the case could not be classified, not that
            # there is no change.
            ans = {"label": "insufficient_data", "onset_time": None}
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as f:
            f.write(json.dumps(ans, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
