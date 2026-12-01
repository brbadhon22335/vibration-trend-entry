"""Vibration trend classification and onset estimation.

Reads one JSON line {"timestamps": [...], "values": [...]} from
MAKEFUN_INPUT_DIR/<id>.in and writes {"label": ..., "onset_time": ...}
to MAKEFUN_OUTPUT_DIR/<id>.out (same stem).

Method (log space, values are positive amplitudes):
  1. Split off low "floor" (inactive) readings: the largest gap in the
     sorted log-values, if >= 0.30 dex and the lower cluster's median is
     <= 0.5x the upper cluster's 25th percentile.
  2. Drop isolated glitches (a reading far from both neighbours while
     the neighbours agree).
  3. Rules A/B on active (non-floor) readings: <15 readings, or a span
     < 14 days -> insufficient_data.
  4. Scan for the earliest sustained level departure with a two-window
     median test; classify the post-onset shape as sustained_rise /
     step_stable / spike_recovery; require the confirmation counts and
     spans, else insufficient_data (rule C / unconfirmed).
  5. A short elevated tail with no confirmed change is rule C
     (insufficient_data), unless it decays back (restart transient) or
     merely returns to an earlier high level (no_change).
  6. Otherwise no_change.
Only the Python standard library is used. Deterministic, O(n log n).
"""

import json
import math
import os
import sys


def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    if n % 2:
        return s[m]
    return 0.5 * (s[m - 1] + s[m])


def percentile(xs, q):
    s = sorted(xs)
    if not s:
        return 0.0
    i = min(len(s) - 1, max(0, int(q * len(s))))
    return s[i]


def mad_sigma(xs):
    if len(xs) < 2:
        return 0.0
    m = median(xs)
    return 1.4826 * median([abs(x - m) for x in xs])


def classify(t, v):
    n = len(t)
    logs = [math.log10(x) if x > 0 else -12.0 for x in v]

    # ---- 1. floor split: largest log gap in the lower part ----
    sl = sorted(logs)
    p75 = percentile(sl, 0.75)
    best_gap = 0.0
    best_i = -1
    for i in range(len(sl) - 1):
        if sl[i] >= p75:
            break
        g = sl[i + 1] - sl[i]
        if g > best_gap:
            best_gap = g
            best_i = i
    active = [True] * n
    if best_i >= 0 and best_gap >= 0.30:
        lower = sl[: best_i + 1]
        upper = sl[best_i + 1 :]
        if upper and median(lower) <= 0.5 * percentile(upper, 0.25):
            cut = sl[best_i]
            active = [lg > cut for lg in logs]

    at = [t[i] for i in range(n) if active[i]]
    av = [logs[i] for i in range(n) if active[i]]
    na = len(at)
    if na == 0:
        return "insufficient_data", None

    # ---- 2. isolated glitches (active readings far from both neighbours) ----
    diffs = [av[i + 1] - av[i] for i in range(na - 1)]
    sig_d = mad_sigma(diffs) / math.sqrt(2.0) if diffs else 0.0
    gthresh = max(0.45, 6.0 * sig_d)
    glitch = [False] * na
    for i in range(1, na - 1):
        d1 = abs(av[i] - av[i - 1])
        d2 = abs(av[i] - av[i + 1])
        dn = abs(av[i - 1] - av[i + 1])
        if d1 > gthresh and d2 > gthresh and dn < 0.5 * gthresh:
            glitch[i] = True
    ct = [at[i] for i in range(na) if not glitch[i]]
    cv = [av[i] for i in range(na) if not glitch[i]]
    nc = len(ct)
    if nc < 4:
        ct, cv = at, av
        nc = na

    # ---- 3. rules A / B on active readings (glitches count, floor not) ----
    if na < 15:
        return "insufficient_data", None
    if at[-1] - at[0] < 14.0:
        return "insufficient_data", None

    # noise sigma from successive clean differences
    cdiffs = [cv[i + 1] - cv[i] for i in range(nc - 1)]
    sigma = mad_sigma(cdiffs) / math.sqrt(2.0) if cdiffs else 0.01
    sigma = min(max(sigma, 0.008), 0.12)

    # rolling median (window 5) of clean logs, for peak measurement
    rm = []
    for i in range(nc):
        lo = max(0, i - 2)
        hi = min(nc, i + 3)
        rm.append(median(cv[lo:hi]))

    W = 8
    thresh = max(0.05, 2.5 * sigma)
    # Windows are sized in TIME, not readings: a comparison window spans
    # about 7 days whatever the sampling density (the dev cases run about
    # one reading a day, so W=8 there). A fixed 8-reading window on a dense
    # series would span under a day and a real rise could never clear the
    # threshold; a fixed window on a sparse series would span a month.
    gaps = [ct[i + 1] - ct[i] for i in range(nc - 1)]
    g = median(gaps) if gaps else 1.0
    if g <= 0:
        g = 1.0
    W = max(8, min(200, int(round(7.0 / g))))
    WIDE_N = max(5, min(100, int(round(3.0 / g))))
    W11 = max(11, min(200, int(round(7.0 / g))))
    # Prefix maximum of a CENTERED rolling median (window W11, about 7
    # days): the highest level the series has already sustained. A
    # recurring operating level can never beat its own past maximum. The
    # wide window is immune to brief restart transients (a few elevated
    # readings cannot move a multi-day median).
    rm11 = []
    half = W11 // 2
    for i in range(nc):
        lo = max(0, i - half)
        hi = min(nc, i + half + 1)
        rm11.append(median(cv[lo:hi]))
    prefmax = []
    run = -1e18
    for x in rm11:
        run = max(run, x)
        prefmax.append(run)

    def span_ok(i0, i1):
        # at least 6 clean readings strictly before i0 spanning >=10d,
        # at least 7 clean readings at/after i0 spanning >=14d
        if i0 < 6 or nc - i0 < 7:
            return False
        if ct[i0 - 1] - ct[0] < 10.0:
            return False
        if ct[-1] - ct[i0] < 14.0:
            return False
        return True

    # ---- 4. scan for the earliest sustained departure ----
    # A departure counts only if the post-onset level was not already
    # seen before onset (recurring operating levels): count pre-onset
    # readings above the midpoint between the pre and post levels.
    candidates = []
    k = 0
    while k + W <= nc:
        if k >= 6 and span_ok(k, k):
            pre = median(cv[max(0, k - W):k])
            post = median(cv[k:k + W])
            if post - pre >= thresh:
                # the post window must clear the highest level seen so far
                # even at its 25th percentile: after a real departure the
                # level never dips back below the old sustained high, while
                # a recurring-level false trigger dips back within a few
                # readings. (prefmax is the unlagged prefix maximum of the
                # centered rolling median, about 7 days wide.)
                post25 = percentile(cv[k:k + W], 0.25)
                if post25 <= prefmax[k - 1]:
                    k += 1
                    continue
                # wider post window must stay elevated (kills transients)
                wide = median(cv[k:min(nc, k + WIDE_N)])
                if wide - pre >= 0.7 * thresh:
                    mid = 0.5 * (pre + post)
                    seen = sum(1 for x in cv[:k] if x >= mid)
                    if k == 0 or seen < 0.15 * k:
                        candidates.append(k)
        k += 1

    def shape_and_onset(k):
        pre_level = median(cv[max(0, k - 10):k])
        post_level = median(cv[k:k + W])
        # first clearly elevated reading and the last baseline reading
        mid = pre_level + 0.5 * (post_level - pre_level)
        j1 = k
        while j1 < nc and cv[j1] <= mid:
            j1 += 1
        if j1 >= nc:
            j1 = k
        j0 = j1 - 1
        while j0 > 0 and cv[j0] > mid:
            j0 -= 1
        onset = 0.5 * (ct[j0] + ct[j1]) if j1 > j0 else ct[k]
        # confirmation counts/spans around the onset time
        pre_n = sum(1 for x in at if x < onset)
        post_n = sum(1 for x in at if x >= onset)
        pre_span = (max([x for x in at if x < onset], default=at[0])
                    - at[0]) if pre_n else 0.0
        post_span = (at[-1]
                     - min([x for x in at if x >= onset],
                           default=at[-1])) if post_n else 0.0
        if pre_n < 6 or pre_span < 10.0 or post_n < 7 or post_span < 14.0:
            return None, onset
        early_seg = cv[j1 + 2:min(nc, j1 + 2 + max(3, (nc - j1) // 4))]
        early_post = median(early_seg) if early_seg else post_level
        late = median(cv[max(0, nc - 8):])
        peak = max(rm[j1:]) if j1 < nc else post_level
        # spike: clear peak, late level mostly back to baseline
        if (peak - pre_level >= thresh
                and late - pre_level < 0.5 * (peak - pre_level)):
            return "spike_recovery", onset
        # rise: level still climbing through the end
        if late - early_post > max(0.10, 3.0 * sigma):
            return "sustained_rise", onset
        return "step_stable", onset

    for k in candidates:
        label, onset = shape_and_onset(k)
        if label is not None:
            return label, onset

    if candidates:
        # a departure was seen but no confirmed change
        return "insufficient_data", None

    # ---- 5. short elevated tail? (rule C) ----
    base = median(cv[:-5]) if nc > 10 else median(cv)
    tail = cv[-5:]
    tail_med = median(tail)
    tail_thresh = max(0.15, 6.0 * sigma)
    if tail_med - base >= tail_thresh:
        # count elevated tail readings (from the end backwards)
        cnt = 0
        j = nc - 1
        while j >= 0 and cv[j] > base + 0.5 * tail_thresh:
            cnt += 1
            j -= 1
        if 2 <= cnt <= 5:
            # decaying transient? last reading back near baseline
            if cv[-1] - base < 0.5 * tail_thresh:
                return "no_change", None
            # return to an earlier high level?
            before = rm[:max(0, nc - cnt - 1)]
            if before and max(before) >= tail_med - 0.05:
                return "no_change", None
            return "insufficient_data", None
        if cnt > 5:
            # long elevated tail the scan missed: treat as unconfirmed
            return "insufficient_data", None

    return "no_change", None


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    files = [f for f in os.listdir(in_dir) if f.endswith(".in")]
    os.makedirs(out_dir, exist_ok=True)
    for fname in files:
        stem = fname[:-3]
        with open(os.path.join(in_dir, fname), "r", encoding="utf-8") as fh:
            data = json.load(fh)
        t = [float(x) for x in data["timestamps"]]
        v = [float(x) for x in data["values"]]
        label, onset = classify(t, v)
        if onset is not None:
            onset = min(max(onset, t[0]), t[-1])
        out = {"label": label, "onset_time": onset}
        with open(os.path.join(out_dir, stem + ".out"),
                  "w", encoding="utf-8") as fh:
            fh.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
