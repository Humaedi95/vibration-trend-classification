"""Vibration trend classification and onset estimation.

Reads one JSON line {"timestamps": [...], "values": [...]} per .in file
from MAKEFUN_INPUT_DIR and writes {"label": ..., "onset_time": ...}
to the matching .out file in MAKEFUN_OUTPUT_DIR.

Method (log-amplitude domain, robust medians throughout):
  1. Drop inactive floor readings: a low value cluster separated from
     the bulk by a large multiplicative gap.
  2. Rules A/B: <15 active readings or <14 days of active span ->
     insufficient_data.
  3. A constant+constant least-squares split scan (prefix sums, O(n))
     finds the main change; a separate peak scan finds brief spikes.
  4. Spike first (one elevated episode + recovery), else step vs
     sustained rise (late vs middle post-change level).
  5. Onset: threshold crossing at 60% of the change, with a line
     crossing back to baseline for long ramps; a sequential scan for
     gradual rises.  Confirmed changes need >=6 pre-onset readings
     spanning >=10 days and >=7 post-onset readings spanning >=14 days;
     a departure confined to the very end is insufficient_data.
Only the Python standard library is used; no network, no files
outside the input/output directories.
"""

import json
import math
import os
import statistics
import sys


def med(a):
    return statistics.median(a)


def floor_split(t, v):
    """Return the floor cutoff value, or None when there is no floor.

    The floor is a low cluster separated from the rest by a large
    multiplicative gap.  A split is accepted when the lower cluster's
    median is far below the upper cluster's median; in the ambiguous
    band the two clusters must also interleave in time (a real step's
    baseline never recurs after the plateau starts).
    """
    s = sorted(v)
    q75 = s[int(0.75 * len(s))]
    best = None
    for i in range(len(s) - 1):
        if 0 < s[i] <= 0.5 * q75:
            r = s[i + 1] / s[i]
            if best is None or r > best[0]:
                best = (r, i)
    if best is None or best[0] < 1.4:
        return None
    i = best[1]
    lo, hi = s[:i + 1], s[i + 1:]
    mr = med(lo) / med(hi)
    if mr < 0.15:
        return s[i]
    if mr < 0.30:
        tlo = [tt for tt, x in zip(t, v) if x <= s[i]]
        thi = [tt for tt, x in zip(t, v) if x > s[i]]
        n_after = sum(1 for tt in tlo if tt > min(thi))
        n_before = sum(1 for tt in thi if tt < max(tlo))
        if n_after >= 3 and n_before >= 3:
            return s[i]
    return None


def refine(ta, ya, k, pm, target):
    """Onset from a threshold crossing, with a ramp back-extrapolation.

    Finds the first reading clearly above baseline (60% of the way to
    the post-change level, sustained over the next 3 readings).  When
    the departure is a long ramp, a line through the ramp readings is
    extrapolated back to the baseline level instead.
    """
    delta = target - pm
    thr = pm + 0.6 * delta
    start = max(0, k - 8)
    jc = None
    for j in range(start, len(ya)):
        if ya[j] >= thr and med(ya[j:j + 3]) >= thr:
            jc = j
            break
    if jc is None:
        return (ta[k - 1] + ta[k]) / 2
    dep = None
    for j in range(start, jc + 1):
        if ya[j] > pm + 0.1 * delta:
            dep = j
            break
    if dep is not None and ta[jc] - ta[dep] > 2.0:
        pts = [(ta[j], ya[j]) for j in range(dep, jc + 1)
               if ya[j] > pm + 0.1 * delta]
        if len(pts) >= 3:
            mt = sum(p[0] for p in pts) / len(pts)
            my = sum(p[1] for p in pts) / len(pts)
            den = sum((p[0] - mt) ** 2 for p in pts)
            if den > 1e-9:
                sl = sum((p[0] - mt) * (p[1] - my) for p in pts) / den
                if sl > 0.03:
                    ts = mt + (pm - my) / sl
                    if ta[jc] - 10 <= ts <= ta[jc]:
                        return ts
    return (ta[jc - 1] + ta[jc]) / 2 if jc > 0 else ta[jc]


def rise_onset(ta, ya, fallback):
    """Onset of a gradual rise: first sustained departure from the
    early baseline, with the threshold set from early-series noise."""
    n = len(ya)
    base = med(ya[:8])
    early = ya[:12]
    s = max(1.4826 * med([abs(y - med(early)) for y in early]), 0.02)
    thr = base + max(0.15, 2.5 * s)
    for j in range(1, n - 9):
        if med(ya[j:j + 5]) >= thr and med(ya[j + 5:j + 10]) >= thr:
            return (ta[j - 1] + ta[j]) / 2
    return fallback


def classify(t, v):
    """Return (label, onset_time) for one series."""
    f = floor_split(t, v)
    act = [(tt, x) for tt, x in zip(t, v) if f is None or x > f]
    ta = [a for a, _ in act]
    ya = [math.log(x) for _, x in act]
    n = len(act)
    if n < 15:
        return "insufficient_data", None
    if ta[-1] - ta[0] < 14:
        return "insufficient_data", None

    # Winsorise isolated glitches against a 7-reading local median.
    yw = list(ya)
    for i in range(n):
        m = med(ya[max(0, i - 3):min(n, i + 4)])
        if abs(ya[i] - m) > 0.8:
            yw[i] = m

    # Noise scale from successive differences (robust to trend).
    diffs = [ya[i + 1] - ya[i] for i in range(n - 1)]
    md = med(diffs) if diffs else 0.0
    s_diff = max(1.4826 * med([abs(d - md) for d in diffs])
                 / math.sqrt(2), 0.02) if diffs else 0.05

    # Constant+constant split scan by least squares (prefix sums).
    sy = [0.0]
    syy = [0.0]
    for y in yw:
        sy.append(sy[-1] + y)
        syy.append(syy[-1] + y * y)

    def sse(a, b):
        m = b - a
        if m <= 0:
            return 0.0
        mu = (sy[b] - sy[a]) / m
        return (syy[b] - syy[a]) - m * mu * mu

    best = None
    for k in range(n):
        if k < 6 or n - k < 7:
            continue
        if ta[k - 1] - ta[0] < 10 or ta[-1] - ta[k] < 14:
            continue
        tot = sse(0, k) + sse(k, n)
        if best is None or tot < best[0]:
            best = (tot, k)
    if best is None:
        return "no_change", None
    _, k = best

    pm = med(ya[:k])
    post = ya[k:]
    qm = med(post)
    roll = [med(ya[max(0, i - 2):min(n, i + 3)]) for i in range(n)]
    sufmax = [float("-inf")] * (n + 1)
    for i in range(n - 1, -1, -1):
        sufmax[i] = roll[i] if roll[i] > sufmax[i + 1] else sufmax[i + 1]
    peak = sufmax[k]
    m = len(post) // 3
    midm = med(post[m:2 * m]) if m > 0 else qm
    latem = med(post[2 * m:]) if m > 0 else qm
    se = 1.25 * s_diff / math.sqrt(min(k, n - k))
    mx = qm - pm

    lab = None
    on = None

    # Spike scan: earliest valid split maximising (post peak - pre mean).
    # The SSE scan alone cannot place a brief spike: putting it before
    # or after the split costs the same SSE.
    ks = None
    for kk in range(n):
        if kk < 6 or n - kk < 7:
            continue
        if ta[kk - 1] - ta[0] < 10 or ta[-1] - ta[kk] < 14:
            continue
        sc = sufmax[kk] - sy[kk] / kk
        if ks is None or sc > ks[0]:
            ks = (sc, kk)
    if ks is not None:
        _, ksp = ks
        pmsp = med(ya[:ksp])
        postsp = ya[ksp:]
        peaksp = sufmax[ksp]
        msp = len(postsp) // 3
        latesp = med(postsp[2 * msp:]) if msp > 0 else med(postsp)
        if (peaksp - pmsp) >= 0.12 and (latesp - pmsp) < 0.5 * (peaksp - pmsp):
            eth = pmsp + 0.7 * (peaksp - pmsp)
            idx = [j for j in range(ksp, n) if ya[j] > eth]
            eps = []
            for j in idx:
                if eps and ta[j] - ta[eps[-1][-1]] > 3.0:
                    eps.append([j])
                elif eps:
                    eps[-1].append(j)
                else:
                    eps = [[j]]
            if eps:
                main = max(eps, key=len)
                after = sum(len(e) for e in eps if e[0] > main[-1])
                if (len(main) >= 4 and (ta[main[-1]] - ta[main[0]]) >= 2.0
                        and after <= 2):
                    lab = "spike_recovery"
                    on = refine(ta, ya, ksp, pmsp, peaksp)

    # Fallback spike check at the SSE split (covers spikes the peak
    # scan anchors late), then step / sustained rise.
    if lab is None and (peak - pm) >= 0.12 and (latem - pm) < 0.5 * (peak - pm):
        eth = pm + 0.7 * (peak - pm)
        idx = [j for j in range(k, n) if ya[j] > eth]
        eps = []
        for j in idx:
            if eps and ta[j] - ta[eps[-1][-1]] > 3.0:
                eps.append([j])
            elif eps:
                eps[-1].append(j)
            else:
                eps = [[j]]
        if eps:
            main = max(eps, key=len)
            after = sum(len(e) for e in eps if e[0] > main[-1])
            if (len(main) >= 4 and (ta[main[-1]] - ta[main[0]]) >= 2.0
                    and after <= 2):
                lab = "spike_recovery"
                on = refine(ta, ya, k, pm, peak)
    if lab is None and mx >= 0.12 and mx >= 6 * se:
        if latem - midm > 0.12:
            lab = "sustained_rise"
            on = rise_onset(ta, ya, (ta[k - 1] + ta[k]) / 2)
        else:
            lab = "step_stable"
            on = refine(ta, ya, k, pm, qm)
            # A two-stage rise hides its first stage inside the pre
            # segment of the main split: if the pre level itself rose
            # substantially before the split, it is a rise, not a step.
            third = max(6, k // 3)
            pre_early = med(ya[:third])
            pre_late = med(ya[k - third:k])
            if (pre_late - pre_early) > 0.12 and \
                    (pre_late - pre_early) > 0.25 * mx:
                lab = "sustained_rise"
                on = rise_onset(ta, ya, (ta[k - 1] + ta[k]) / 2)

    if lab is None:
        # Rule C: a clear upward departure only at the very end, with
        # 2-5 elevated readings, or an ambiguous 6+ readings spanning
        # under 14 days, is insufficient data.
        base = med(ya[:max(1, int(0.7 * n))])
        tail = [j for j in range(n)
                if ta[j] > ta[-1] - 7 and ya[j] > base + 0.15]
        if 2 <= len(tail) <= 5 and med([ya[j] for j in tail]) > base + 0.15:
            return "insufficient_data", None
        elev = [j for j in range(n)
                if ta[j] > ta[-1] - 14 and ya[j] > base + 0.15]
        if len(elev) >= 6 and (ta[elev[-1]] - ta[elev[0]]) < 14:
            return "insufficient_data", None
        return "no_change", None

    # A confirmed change needs >=6 readings spanning >=10 days before
    # onset and >=7 readings spanning >=14 days at/after onset.
    pre = [j for j in range(n) if ta[j] < on]
    post_i = [j for j in range(n) if ta[j] >= on]
    if len(pre) < 6 or (ta[pre[-1]] - ta[pre[0]]) < 10:
        return "no_change", None
    if len(post_i) < 7 or (ta[post_i[-1]] - ta[post_i[0]]) < 14:
        return "insufficient_data", None
    on = min(max(on, ta[0]), ta[-1])
    return lab, round(on, 4)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    try:
        names = sorted(fn for fn in os.listdir(in_dir) if fn.endswith(".in"))
    except OSError:
        names = []
    for fn in names:
        stem = fn[:-3]
        try:
            with open(os.path.join(in_dir, fn), encoding="utf-8") as fh:
                data = json.loads(fh.readline())
            t = [float(x) for x in data["timestamps"]]
            v = [float(x) for x in data["values"]]
            if len(t) != len(v) or len(t) < 4 or any(x <= 0 for x in v):
                raise ValueError("bad series")
            label, onset = classify(t, v)
        except Exception:
            label, onset = "no_change", None
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as fh:
            fh.write(json.dumps({"label": label, "onset_time": onset}) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
