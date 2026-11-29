#!/usr/bin/env python3
"""Vibration trend classification and onset estimation.

Reads one UTF-8 JSON line per .in file in MAKEFUN_INPUT_DIR (default /input)
with keys "timestamps" and "values", and writes one UTF-8 JSON line per
matching .out file in MAKEFUN_OUTPUT_DIR (default /output) with keys "label"
and "onset_time".

Method (all in log-amplitude space, so it is scale free):
  1. Inactive floor readings (very low values logged while the machine is
     idle) are recognised as long runs of readings below a threshold and
     removed from the active set.  The threshold is p75/10, raised to the
     midpoint of the largest log-gap when that gap cleanly splits a tiny
     idle cluster from a short active tail (a rule-A/B tail must not be
     mistaken for the machine's operating level).  Isolated low readings
     stay active: they are glitches, and their timestamps still count.
  2. A smoothed "upper level" series is built: the 80th percentile of the
     log values inside a +-5 day window (and a +-2 day window for short
     events).  It tracks the high operating level, so daily/weekly cycles,
     glitches and restart transients do not move it.
  3. The baseline is the median of that series over the first 40% of the
     series (shrunk to the first 20% when that is much lower, which happens
     when sparse sampling lets the 40% window cross a change).  A trailing
     baseline (median over the 30-to-14 days before each point) tracks slow
     drift, so a drifting baseline is not mistaken for a change.  A
     departure is a sustained rise of the smoothed level above both
     baselines by more than 0.13 in log (about +14%).
  4. Each candidate departure is refined to an onset: the first time the
     median of three consecutive raw readings exceeds the baseline by 0.13,
     searching at most 3 days before the smoothed region starts (so a noise
     excursion a few days earlier cannot hijack the onset).  A brief,
     monotonically decaying elevation is a restart transient and is
     discarded; a sustained departure that cannot be confirmed is
     insufficient_data (rule C / the ambiguous zone).
  5. Onset is lag-corrected for very slow rises: the median-of-3 fires only
     once the level has risen 0.13 above baseline, which is late when the
     rise is slow.  The correction subtracts 0.13 / (local early-post
     slope), capped at 25 days, and only when the level at the detected
     onset is near the threshold (a step jumps far past it) and the level is
     still rising at the end.
  6. A confirmed change is a spike when the level recovers most of the way
     back to baseline (judged on raw-value percentiles -- the median of the
     three largest post-onset readings, since smoothing understates spike
     peaks and a sparse spike hides below the 95th percentile), a sustained
     rise when the level is still climbing at the end, and a step when it
     settles on a plateau.

Standard library only.  Deterministic: no randomness, no wall-clock use.
"""

import json
import math
import os
from bisect import bisect_left, bisect_right

DEP = 0.13          # log-level departure threshold (about +14%)
Q_SMOOTH = 0.80     # percentile of the smoothed (upper) level
MIN_ACTIVE = 15     # rule A
MIN_SPAN = 14.0     # rule B, days
MIN_PRE_N = 6       # confirmation: readings strictly before onset
MIN_PRE_SPAN = 10.0
MIN_POST_N = 7      # confirmation: readings at/after onset
MIN_POST_SPAN = 14.0


def _median(xs):
    s = sorted(xs)
    m = len(s)
    if m == 0:
        return 0.0
    if m % 2:
        return s[m // 2]
    return 0.5 * (s[m // 2 - 1] + s[m // 2])


def _pct_sorted(s, q):
    """q-th percentile of an already sorted list."""
    m = len(s)
    if m == 0:
        return 0.0
    if m == 1:
        return s[0]
    return s[int(q * (m - 1))]


def _smooth(at, ay, half, q=Q_SMOOTH):
    """Upper-level series at a decimated set of active readings.

    Returns (ts, ss): times and smoothed log levels.  The window widens
    until it holds at least 7 readings, and very long series are decimated
    to about 2000 points so the run stays fast.
    """
    n = len(at)
    if n == 0:
        return [], []
    stride = 1
    if n > 2000:
        stride = (n + 1999) // 2000
    idxs = list(range(0, n, stride))
    if idxs[-1] != n - 1:
        idxs.append(n - 1)
    ts = []
    ss = []
    for i in idxs:
        ti = at[i]
        lo = None
        hi = None
        for h in (half, half * 2.0, half * 4.0, half * 8.0):
            lo = bisect_left(at, ti - h)
            hi = bisect_right(at, ti + h)
            if hi - lo >= 7 or h >= half * 8.0:
                break
        cnt = hi - lo
        if cnt > 41:
            step = (cnt + 40) // 41
            vals = sorted(ay[k] for k in range(lo, hi, step))
        else:
            vals = sorted(ay[lo:hi])
        ts.append(ti)
        ss.append(_pct_sorted(vals, q))
    return ts, ss


def _floor_mask(t, v):
    """True for readings that belong to an inactive (idle) floor stretch."""
    n = len(t)
    srt = sorted(v)
    p75 = srt[int(0.75 * (n - 1))]
    thresh = p75 / 10.0
    # Gap-based second threshold: a clean split between a tiny-valued low
    # cluster (idle floor) and the active level, applied only when the high
    # cluster is short/few (a rule-A/B tail), so a big step is never
    # mistaken for the floor.
    ly = sorted(math.log(x) if x > 0 else -30.0 for x in v)
    best_gap = 0.0
    best_i = -1
    for i in range(n - 1):
        g = ly[i + 1] - ly[i]
        if g > best_gap:
            best_gap = g
            best_i = i
    if best_gap >= 0.5 and best_i >= 1:
        low_cluster = ly[:best_i + 1]
        high_cluster = ly[best_i + 1:]
        low_med = math.exp(_median(low_cluster))
        high_med = math.exp(_median(high_cluster))
        ht = [t[k] for k in range(n)
              if (math.log(v[k]) if v[k] > 0 else -30.0) > ly[best_i + 1]]
        if (low_med < 0.25 and high_med / max(low_med, 1e-9) >= 3.0
                and (len(high_cluster) < 15
                     or (ht and ht[-1] - ht[0] < 14.0))):
            gap_thr = math.exp(0.5 * (ly[best_i] + ly[best_i + 1]))
            thresh = max(thresh, gap_thr)
    inactive = [False] * n
    i = 0
    while i < n:
        if v[i] >= thresh:
            i += 1
            continue
        j = i
        while j + 1 < n and v[j + 1] < thresh:
            j += 1
        cnt = j - i + 1
        span = t[j] - t[i]
        if (cnt >= 3 and span >= 1.5) or (cnt >= 2 and span >= 5.0):
            for k in range(i, j + 1):
                inactive[k] = True
        i = j + 1
    return inactive


def _regions_from(ts, ss, base, trail_lo=30.0, trail_hi=14.0):
    """Start times of sustained departures of the smoothed level.

    A departure is where the median of five consecutive sig values exceeds
    DEP, with sig = ss - max(baseline, trailing baseline).  The trailing
    baseline is the median of the smoothed series over the 30-to-14 days
    before each point, so slow drift does not trigger a departure.
    """
    m = len(ts)
    trail = []
    for i, ti in enumerate(ts):
        lo = bisect_left(ts, ti - trail_lo)
        hi = bisect_right(ts, ti - trail_hi)
        trail.append(_median(ss[lo:hi]) if hi - lo >= 3 else base)
    sig = [ss[i] - max(base, trail[i]) for i in range(m)]
    med5 = [_median(sig[i:i + 5]) for i in range(m)]
    regions = []
    i = 0
    while i < m:
        if med5[i] <= DEP:
            i += 1
            continue
        j = i
        while j + 1 < m and med5[j + 1] > DEP:
            j += 1
        regions.append(ts[i])
        i = j + 1
    return regions


def _seg_median(ts, ss, t0, t1, min_pts=3):
    """Median of ss for ts in [t0, t1]; falls back to nearest points."""
    lo = bisect_left(ts, t0)
    hi = bisect_right(ts, t1)
    if hi - lo >= min_pts:
        return _median(ss[lo:hi])
    mid = 0.5 * (t0 + t1)
    k = bisect_left(ts, mid)
    a = max(0, k - min_pts // 2)
    b = min(len(ts), a + min_pts)
    a = max(0, b - min_pts)
    if b - a == 0:
        return ss[-1] if ss else 0.0
    return _median(ss[a:b])


def _elevated_run(at, ay, base, onset):
    """First run of raw readings elevated above base + DEP, near onset.

    Returns (duration_days, count, decaying) where decaying means the last
    third of the run sits clearly below the first third (a transient that
    decays from its start, rather than a sustained elevation).
    """
    n = len(at)
    i = bisect_left(at, onset - 2.0)
    while i < n and ay[i] <= base + DEP:
        i += 1
    if i >= n:
        return 0.0, 0, False
    last = i
    j = i
    k = i + 1
    while k < n:
        if ay[k] > base + DEP:
            if at[k] - at[last] < 5.0:
                last = k
                j = k
            else:
                break
        k += 1
    vals = [ay[p] for p in range(i, j + 1) if ay[p] > base + DEP]
    cnt = len(vals)
    if cnt == 0:
        return 0.0, 0, False
    dur = at[j] - at[i]
    decaying = False
    if cnt >= 6:
        third = max(1, cnt // 3)
        decaying = (_median(vals[:third]) - _median(vals[-third:])) > 0.16
    elif cnt >= 3:
        decaying = (vals[0] - vals[-1]) > 0.22
    return dur, cnt, decaying


def classify(t, v):
    """Return (label, onset_time or None)."""
    n = len(t)
    if n < 4:
        return "insufficient_data", None
    y = [math.log(x) if x > 0 else -30.0 for x in v]

    # ---- 1. inactive floor readings -------------------------------------
    inactive = _floor_mask(t, v)
    at = [t[k] for k in range(n) if not inactive[k]]
    ay = [y[k] for k in range(n) if not inactive[k]]
    na = len(at)
    # ---- rules A and B ---------------------------------------------------
    if na < MIN_ACTIVE:
        return "insufficient_data", None
    t0 = at[0]
    t_end = at[-1]
    if t_end - t0 < MIN_SPAN:
        return "insufficient_data", None

    # ---- 2. smoothed upper level and baseline ---------------------------
    ts, ss = _smooth(at, ay, 5.0)
    if len(ts) < 8:
        return "no_change", None
    # baseline: median of the smoothed series over the first 40% of points;
    # shrink to the first 20% when that is much lower (the 40% window
    # crossed a change under sparse sampling)
    k40 = max(6, int(len(ts) * 0.4))
    k20 = max(6, int(len(ts) * 0.2))
    base = _median(ss[:k40])
    b20 = _median(ss[:k20])
    if math.exp(b20) * 1.3 < math.exp(base):
        base = b20

    # ---- 3. candidate departures (slow and fast series) -----------------
    cand = _regions_from(ts, ss, base)
    fs_ts, fs = _smooth(at, ay, 2.0)
    fbase = _median(fs[:max(6, int(len(fs) * 0.4))])
    cand += _regions_from(fs_ts, fs, fbase)
    cand = sorted(set(cand))

    for t_cand in cand:
        # ---- 4. refined onset: median of 3 raw readings above base+DEP --
        # Narrow backward window so a noise excursion a few days before the
        # region cannot hijack the onset.
        onset = None
        lo = bisect_left(at, t_cand - 3.0)
        hi = bisect_right(at, t_cand + 14.0)
        for j in range(lo, min(hi, na)):
            take = ay[j:j + 3]
            if len(take) >= 2 and _median(take) > base + DEP:
                onset = at[j]
                break
        if onset is None:
            continue
        # transient check on the raw elevated run
        dur, cnt, decaying = _elevated_run(at, ay, base, onset)
        if cnt >= 2 and (dur < 2.0 or (dur < 3.0 and decaying)):
            continue  # restart transient / lone glitch cluster
        if cnt < 2:
            continue  # smoothed wiggle, nothing in the raw data

        # ---- 5. slow-rise lag correction, before classification ---------
        # The slope is measured over a short window just after the detected
        # onset so it tracks the local slope at the crossing (sqrt and
        # two-stage rises are fast early and would otherwise be
        # over-corrected).  Only a gradual crossing is corrected: the level
        # at the detected onset must be near the threshold (a step jumps
        # far past it) and the level must still be rising at the end.
        a = _seg_median(ts, ss, onset, onset + 4.0, 3)
        b = _seg_median(ts, ss, onset + 4.0, onset + 8.0, 3)
        slope_e = (b - a) / 4.0 if (onset + 8.0) <= t_end else 0.0
        onset_c = onset
        if slope_e < 0.03 and slope_e > 0.002:
            if (a - base) < 0.35:
                late0 = _seg_median(ts, ss, t_end - 14.0, t_end, 7)
                if late0 - b > 0.05:
                    onset_c = max(t0, onset - min(25.0, DEP / slope_e))

        # ---- 6. confirmation, using the corrected onset when it holds ---
        confirmed = False
        for o_try in (onset_c, onset):
            pre_i = bisect_left(at, o_try)
            pre_n = pre_i
            pre_span = (at[pre_i - 1] - t0) if pre_n > 0 else 0.0
            post_n = na - pre_i
            post_span = t_end - o_try if post_n > 0 else 0.0
            if (pre_n >= MIN_PRE_N and pre_span >= MIN_PRE_SPAN
                    and post_n >= MIN_POST_N and post_span >= MIN_POST_SPAN):
                onset = o_try
                confirmed = True
                break
        if not confirmed:
            return "insufficient_data", None

        # ---- 7. classify the confirmed change ---------------------------
        post_lo = bisect_left(ts, onset)
        if len(ts) - post_lo < 3:
            return "no_change", None
        # raw-percentile spike test (smoothing understates spike peaks);
        # the peak is the median of the three largest post-onset readings,
        # so a sparse spike is not hidden below a high percentile.
        pre_vals = [ay[k] for k in range(na)
                    if onset - 30.0 <= at[k] < onset]
        if len(pre_vals) < 5:
            pre_vals = [ay[k] for k in range(na) if at[k] < onset]
        base_raw = _pct_sorted(sorted(pre_vals), 0.80) if pre_vals else base
        post_vals = [ay[k] for k in range(na) if at[k] >= onset]
        top = sorted(post_vals)[-3:]
        peak_raw = _median(top) if top else -30.0
        late_vals = [ay[k] for k in range(na) if at[k] >= t_end - 14.0]
        if len(late_vals) < 7:
            late_vals = ay[-7:]
        late_raw = _pct_sorted(sorted(late_vals), 0.80)
        peak_r = peak_raw - base_raw
        late_r = late_raw - base_raw
        if peak_r < 0.15:
            continue  # no sustained elevation after all
        if peak_r > 0.20 and late_r < 0.4 * peak_r:
            return "spike_recovery", round(onset, 4)
        # rise vs step: still climbing at the end?
        lo4 = bisect_left(ts, t_end - max(14.0, 0.25 * (t_end - onset)))
        if len(ts) - lo4 < 3:
            lo4 = max(0, len(ts) - 7)
        xs = ts[lo4:]
        ys = ss[lo4:]
        mm = len(xs)
        mx = sum(xs) / mm
        my = sum(ys) / mm
        num = sum((x - mx) * (yy - my) for x, yy in zip(xs, ys))
        den = sum((x - mx) ** 2 for x in xs)
        slope = num / den if den > 0 else 0.0
        end_rise = slope * 14.0
        mid = _seg_median(ts, ss,
                          onset + (t_end - onset) / 3.0,
                          onset + 2.0 * (t_end - onset) / 3.0, 3)
        late = _seg_median(ts, ss, t_end - 14.0, t_end, 7)
        if end_rise > 0.05 or ((late - mid) > 0.25 and end_rise > -0.02):
            return "sustained_rise", round(onset, 4)
        return "step_stable", round(onset, 4)

    return "no_change", None


def process(in_path, out_path):
    with open(in_path, "r", encoding="utf-8") as f:
        data = json.load(f)
    t = data["timestamps"]
    v = data["values"]
    label, onset = classify(t, v)
    with open(out_path, "w", encoding="utf-8") as f:
        f.write(json.dumps({"label": label, "onset_time": onset}) + "\n")


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    names = sorted(os.listdir(in_dir))
    for name in names:
        if name.endswith(".in"):
            stem = name[:-3]
            try:
                process(os.path.join(in_dir, name),
                        os.path.join(out_dir, stem + ".out"))
            except Exception:
                # never crash a case: emit a valid, if uninformative, answer
                with open(os.path.join(out_dir, stem + ".out"),
                          "w", encoding="utf-8") as f:
                    f.write(json.dumps({"label": "no_change",
                                        "onset_time": None}) + "\n")


if __name__ == "__main__":
    main()
