#!/usr/bin/env python3
"""Vibration trend classification and onset estimation.

Reads one JSON line per case from MAKEFUN_INPUT_DIR (default /input):
{"timestamps": [...], "values": [...]} and writes one JSON line per case
to MAKEFUN_OUTPUT_DIR (default /output) with the same stem:
{"label": <one of five labels>, "onset_time": <number or null>}.

Method (from first principles, stdlib only):
  * work in log10(value): changes here are multiplicative.
  * inactive floor readings form a tight low cluster separated from the
    active readings by a large gap in sorted log-values; drop them.
  * brief restart transients / isolated glitches are short runs of
    readings far above the local level, flanked by baseline on both
    sides; drop them from level estimation (they still count as active
    readings for the data-sufficiency rules).
  * a robust level curve: rolling 85th percentile over ~16-24 readings,
    sampled every 4 readings. The upper quantile tracks the operating
    level even when the machine alternates between two recurring levels.
  * the flat baseline is the anchored prefix of that curve; a change is
    a departure of the curve peak from the baseline beyond
    max(0.07 log10, 5 * noise).
  * onset is where a trailing 9-reading 75th-percentile curve first
    crosses baseline + max(2.5 * noise, 0.05 log10) and stays there.
  * post-change shape decides the label: peak then return to baseline
    is a spike; a level that keeps climbing to the end is a sustained
    rise; a level that settles flat is a step.
  * rules A / B / C from the brief decide insufficient_data.
"""

import json
import math
import os
import sys
from statistics import median

LABELS = ("sustained_rise", "step_stable", "spike_recovery",
          "no_change", "insufficient_data")


def _med(xs):
    return median(xs)


def _mad(xs, c):
    return _med([abs(v - c) for v in xs])


def _pctl(xs, q):
    """Nearest-rank percentile of a non-empty list."""
    s = sorted(xs)
    n = len(s)
    if n == 1:
        return s[0]
    k = int(math.ceil(q * n)) - 1
    return s[max(0, min(n - 1, k))]


def _floor_keep(t, v):
    """True for readings that are NOT low inactive (floor) readings.

    Floor readings sit in a tight cluster far below the active level:
    the largest gap between consecutive sorted log-values below the
    overall median marks the split, when the gap is wide (>= 0.4 in
    log10, i.e. ~2.5x) and the low group is much lower than the rest.
    A low group confined to the early part of the series is a rising
    baseline, not a floor, so it is kept (unless it is tiny).
    """
    n = len(v)
    order = sorted(range(n), key=lambda i: v[i])
    sv = [v[i] for i in order]
    lv = [math.log10(x) for x in sv]
    m = _med(v)
    best_g, best_j = 0.0, -1
    for j in range(n - 1):
        if sv[j + 1] >= m:
            break
        g = lv[j + 1] - lv[j]
        if g > best_g:
            best_g, best_j = g, j
    if best_j < 0 or best_g < 0.4:
        return [True] * n
    low, high = sv[:best_j + 1], sv[best_j + 1:]
    if _med(low) > 0.25 * _med(high):
        return [True] * n
    lt = [t[i] for i in order[:best_j + 1]]
    if max(lt) - min(lt) < 0.5 * (t[-1] - t[0]) and len(low) > 3:
        return [True] * n
    keep = [True] * n
    for i in order[:best_j + 1]:
        keep[i] = False
    return keep


def _flag_glitches(t, v):
    """True for transient / glitch readings to exclude from levels.

    A transient is a run of 1-6 readings more than 1.4x the local
    median (plus a decaying tail while still above 1.12x), spanning
    under 7 days, with readings near the local median on both sides.
    Neighbourhoods whose values spread widely (daily/weekly cycles,
    two recurring operating levels) are never flagged: there a high
    reading is an ordinary operating level, not a glitch.
    """
    n = len(v)
    gl = [False] * n
    lv = [math.log10(x) for x in v]
    lg14, lg12, lg125 = math.log10(1.4), math.log10(1.12), math.log10(1.25)
    i = 0
    while i < n:
        lo, hi = max(0, i - 6), min(n, i + 7)
        nb = [lv[j] for j in range(lo, hi) if j != i]
        if len(nb) < 4:
            i += 1
            continue
        lm = _med(nb)
        raw = [10.0 ** x for x in nb]
        if _pctl(raw, 0.75) / max(1e-12, _pctl(raw, 0.25)) > 2.0:
            i += 1
            continue
        if lv[i] - lm > lg14:
            j = i
            while j < n and lv[j] - lm > lg14:
                j += 1
            ext = 0
            while j < n and ext < 4 and lv[j] - lm > lg12:
                j += 1
                ext += 1
            # A genuine spike stays elevated; a transient decays back.
            # A lone reading is a glitch by definition.
            if j - i >= 2:
                peak_ex = max(lv[k] - lm for k in range(i, j))
                last_ex = lv[j - 1] - lm
                if last_ex > 0.75 * peak_ex:
                    i = j
                    continue
            if 1 <= j - i <= 6 and t[j - 1] - t[i] < 3:
                ok = True
                for bv in (lv[i - 1] if i > 0 else None,
                           lv[j] if j < n else None):
                    if bv is None or abs(bv - lm) > lg125:
                        ok = False
                if ok:
                    for k in range(i, j):
                        gl[k] = True
            i = j
        else:
            i += 1
    return gl


def _level_curve(tc, vc):
    """Rolling 85th-percentile level curve (log10), sampled every 4 readings.

    Windows are full and never span a long inactive gap: a window
    straddling a weeks-long gap would mix two distant regimes.
    """
    m = len(tc)
    if m == 0:
        return []
    gaps = [tc[i + 1] - tc[i] for i in range(m - 1)]
    med_gap = _med(gaps) if gaps else 0.0
    split_at = max(10.0, 5.0 * med_gap)
    segs = []
    start = 0
    for i, g in enumerate(gaps):
        if g > split_at:
            segs.append((start, i + 1))
            start = i + 1
    segs.append((start, m))
    pts = []
    for a, b in segs:
        n = b - a
        if n < 4:
            continue
        w = max(8, min(24, n // 4))
        if w > n:
            w = n
        s = a
        while s + w <= b:
            win = vc[s:s + w]
            pts.append((_med(tc[s:s + w]), math.log10(_pctl(win, 0.85))))
            s += 4
    if len(pts) < 3:
        pts = [(_med(tc), math.log10(_pctl(vc, 0.85)))]
    return pts


def _rule_c(ta, tc, vc, pts, base, sig):
    """Rule C: a clear upward departure only at the very end, with
    2-5 elevated active readings and under 7 days from the midpoint
    between the last pre-departure reading and the first tail reading
    to the last active reading. A restart transient, a return to an
    earlier high regime, or a lone glitch does not trigger it."""
    eth = base + max(0.10, 4 * sig)
    r = 0
    for x in reversed(vc):
        if math.log10(x) > eth:
            r += 1
        else:
            break
    if 2 <= r <= 5:
        first_tail = tc[len(tc) - r]
        last_pre = tc[len(tc) - r - 1] if len(tc) - r - 1 >= 0 else tc[0]
        mid = (last_pre + first_tail) / 2.0
        if ta[-1] - mid < 7:
            if first_tail - last_pre > 7:
                return ("no_change", None)  # restart transient
            tail_med = _med([math.log10(x) for x in vc[len(vc) - r:]])
            earlier = [y for x, y in pts if x < first_tail]
            if earlier and tail_med - max(earlier) <= max(0.03, 2 * sig):
                return ("no_change", None)  # return to earlier high regime
            return ("insufficient_data", None)
    return ("no_change", None)


def _classify(t, v):
    """Return (label, onset_time)."""
    keep = _floor_keep(t, v)
    ta = [tt for tt, k in zip(t, keep) if k]
    va = [xx for xx, k in zip(v, keep) if k]
    n = len(ta)
    if n < 15:
        return ("insufficient_data", None)  # rule A
    if ta[-1] - ta[0] < 14:
        return ("insufficient_data", None)  # rule B
    gl = _flag_glitches(ta, va)
    tc = [tt for tt, g in zip(ta, gl) if not g]
    vc = [xx for xx, g in zip(va, gl) if not g]
    pts = _level_curve(tc, vc)
    lv = [y for _, y in pts]

    # Flat baseline: anchored prefix of the level curve. The anchor is
    # the lowest of the first three curve points: a later window can
    # already contain the change, but the earliest level is the baseline.
    p0 = min(lv[:3])
    s0 = max(1.4826 * _mad(lv[:3], _med(lv[:3])), 0.008)
    tol = max(0.04, 3 * min(s0, 0.02))
    pref = [lv[0]]
    for y in lv[1:]:
        if abs(y - p0) <= tol:
            pref.append(y)
        else:
            break
    base = _med(pref)
    sig = min(max(1.4826 * _mad(pref, base), 0.008), 0.02)
    thr = max(0.07, 5 * sig)
    if max(lv) - base <= thr:
        return _rule_c(ta, tc, vc, pts, base, sig)

    # Onset: first crossing of the trailing 9-reading p75 curve.
    lf = [math.log10(x) for x in vc]
    f = [_pctl(lf[max(0, i - 8):i + 1], 0.75) for i in range(len(vc))]
    cross_t = base + max(2.5 * sig, 0.05)
    cross = None
    for i in range(len(f)):
        if f[i] > cross_t:
            nxt = [f[j] for j in (i + 1, i + 2) if j < len(f)]
            if not nxt or sum(1 for x in nxt if x > cross_t) >= min(2, len(nxt)):
                cross = i
                break
    if cross is None:
        for k in range(1, len(pts)):
            if pts[k][1] > base + thr:
                onset = (pts[k - 1][0] + pts[k][0]) / 2.0
                break
        else:
            return _rule_c(ta, tc, vc, pts, base, sig)
    else:
        onset = (tc[cross - 1] + tc[cross]) / 2.0 if cross > 0 else tc[0]
    # The trailing window lags a gradual departure, so walk back from
    # the crossing to the last reading still at baseline: onset is the
    # midpoint between it and the first departed reading. This also
    # lands mid-gap when the change falls across an inactive period.
    back_t = base + max(2 * sig, 0.03)
    j = cross if cross is not None else None
    if j is None:
        j = next((i for i, tt in enumerate(tc) if tt >= onset), len(tc) - 1)
    # The crossing reading itself may be a low dip while its window is
    # already elevated: step back to the latest elevated reading first.
    skip = 0
    while j > 0 and math.log10(vc[j]) <= back_t and skip < 9:
        j -= 1
        skip += 1
    while j > 0 and math.log10(vc[j]) > back_t:
        j -= 1
    if j < len(tc) - 1 and math.log10(vc[j]) <= back_t:
        onset = (tc[j] + tc[j + 1]) / 2.0

    # A confirmed change needs >= 6 readings spanning >= 10 days
    # before onset and >= 7 spanning >= 14 days at/after onset.
    before = [tt for tt in ta if tt < onset]
    after = [tt for tt in ta if tt >= onset]
    if (len(before) < 6 or len(after) < 7
            or (before[-1] - before[0] if len(before) > 1 else 0) < 10
            or (after[-1] - after[0]) < 14):
        return _rule_c(ta, tc, vc, pts, base, sig)

    post = [y for x, y in pts if x >= onset] or [lv[-1]]
    peak = max(post)
    end = _med(post[-2:]) if len(post) >= 2 else post[-1]
    peak_time = [x for x, y in pts if y == peak][0]
    if peak - base > thr and end - base < 0.55 * (peak - base) \
            and peak_time < pts[-2][0]:
        # Spike: elevation must be multi-reading and multi-day,
        # otherwise it is a brief transient, not a change.
        eth = base + max(0.05, 3 * sig)
        elev, below = [], 0
        for k in range(len(tc)):
            if tc[k] < onset:
                continue
            if math.log10(vc[k]) > eth:
                elev.append(k)
                below = 0
            else:
                below += 1
                if below >= 3:
                    break
        if len(elev) >= 4 and tc[elev[-1]] - tc[elev[0]] >= 2.0:
            return ("spike_recovery", onset)
        return ("no_change", None)

    # Sustained rise vs step: is the level still climbing over the
    # last half (by time) of the post-onset curve? Robust two-point
    # slope over the first/last two points of that half.
    pp = [(x, y) for x, y in pts if x >= onset]
    mid_t = (onset + pts[-1][0]) / 2.0
    half = [(x, y) for x, y in pp if x >= mid_t] or pp
    rise_amt = 0.0
    if len(half) >= 2:
        lo = _med([y for _, y in half[:2]])
        hi = _med([y for _, y in half[-2:]])
        tlo = _med([x for x, _ in half[:2]])
        thi = _med([x for x, _ in half[-2:]])
        if thi > tlo:
            rise_amt = (hi - lo) / (thi - tlo) * (half[-1][0] - half[0][0])
    if rise_amt > max(0.03, 3 * sig):
        return ("sustained_rise", onset)
    return ("step_stable", onset)


def _answer(text):
    try:
        data = json.loads(text)
        t = [float(x) for x in data["timestamps"]]
        v = [float(x) for x in data["values"]]
        if len(t) != len(v) or len(t) < 4:
            raise ValueError("bad series")
        if any((not math.isfinite(x)) or x <= 0 for x in v):
            raise ValueError("bad values")
        if any(t[i + 1] <= t[i] for i in range(len(t) - 1)):
            raise ValueError("times not increasing")
        label, onset = _classify(t, v)
    except Exception:
        label, onset = "insufficient_data", None
    if label not in LABELS:
        label, onset = "insufficient_data", None
    if label in ("sustained_rise", "step_stable", "spike_recovery"):
        if onset is None or not math.isfinite(onset):
            label, onset = "insufficient_data", None
        else:
            onset = round(float(onset), 6)
    else:
        onset = None
    return json.dumps({"label": label, "onset_time": onset}) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        stem = name[:-3]
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as fh:
            text = fh.read()
        out = _answer(text)
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as fh:
            fh.write(out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
