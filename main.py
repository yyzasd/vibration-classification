"""Vibration trend classification and onset estimation (make.fun bounty).

Reads one JSON line per case from MAKEFUN_INPUT_DIR (<id>.in) with keys
"timestamps" (strictly increasing elapsed days) and "values" (positive
amplitudes), writes {"label": ..., "onset_time": ...} to MAKEFUN_OUTPUT_DIR.

Method (all in log space, standard library only, deterministic):
  1. Remove isolated glitches: a reading far from the medians of its
     neighbours on both sides while those neighbours agree.
  2. Split off inactive floor readings: the largest gap between sorted
     log values, accepted only when the low group is a minority, far
     below the upper group's median, and either time-interleaved with
     the upper group or separated by a very large gap with a wide low
     cluster (a long inactive head, as in a series that only activates
     at the end). Repeated while it applies.
  3. Rules A/B: fewer than 15 active readings, or active span < 14 days
     -> insufficient_data.
  4. Scan for the first departure: median of the next 5 readings vs
     median of the previous 30; a jump clearing both an absolute floor
     and 3x the pre-window MAD means a change. Short elevations are
     skipped as restart transients.
  5. Classify the post-onset trajectory by time thirds: still
     rising -> sustained_rise; recovered most of the way toward the
     pre-change baseline -> spike_recovery; otherwise step_stable.
  6. With no confirmed change, an end-only tail of 2-5 elevated
     readings within 7 days of the departure midpoint -> rule C,
     insufficient_data; otherwise no_change.
"""

import json
import math
import os

LABELS = ("sustained_rise", "step_stable", "spike_recovery",
          "no_change", "insufficient_data")

# log-space thresholds
SCAN_JUMP = 0.13      # window-median jump that signals a departure
ELEV = 0.10           # per-reading elevation vs baseline
GAP_FLOOR = 0.4       # log gap that can separate floor from active
GAP_BIG = 1.7         # log gap for a non-interleaved floor head
RATIO_FLOOR = 1.3     # log ratio upper-median / lower-median for floor


def median(a):
    s = sorted(a)
    n = len(s)
    if n == 0:
        return 0.0
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])


def remove_glitches(t, y):
    """Drop isolated readings far from both neighbouring medians."""
    n = len(y)
    keep = [True] * n
    for i in range(n):
        prev = y[max(0, i - 4):i]
        nxt = y[i + 1:min(n, i + 5)]
        if len(prev) >= 2 and len(nxt) >= 2:
            mp, mn = median(prev), median(nxt)
            if (abs(y[i] - mp) > 1.2 and abs(y[i] - mn) > 1.2
                    and abs(mp - mn) < 0.8):
                keep[i] = False
    return [t[i] for i in range(n) if keep[i]], \
        [y[i] for i in range(n) if keep[i]]


def split_floor(t, y):
    """Split inactive floor readings off the low end (log space).

    Returns (active_t, active_y). May split repeatedly for stacked
    floor levels.
    """
    ta, ya = list(t), list(y)
    for _ in range(3):
        n = len(ya)
        if n < 10:
            break
        order = sorted(range(n), key=lambda i: ya[i])
        ys = [ya[i] for i in order]
        best_gap, best_idx = 0.0, -1
        for i in range(n - 1):
            g = ys[i + 1] - ys[i]
            if g > best_gap:
                best_gap, best_idx = g, i
        lo_n = best_idx + 1
        hi_n = n - lo_n
        if best_gap <= GAP_FLOOR or lo_n < 2 or hi_n < 7:
            break
        if lo_n / n >= 0.6:
            break
        lo_set = set(order[:lo_n])
        lo_med = median(ys[:lo_n])
        hi_med = median(ys[lo_n:])
        if hi_med - lo_med <= RATIO_FLOOR:
            break
        hi_times = [ta[i] for i in range(n) if i not in lo_set]
        lo_times = [ta[i] for i in lo_set]
        interleaved = (min(hi_times) < max(lo_times)
                       and any(lt > min(hi_times) for lt in lo_times))
        # Non-interleaved split only for a long inactive head whose
        # active tail is too short to confirm a change (rule B shape):
        # a real step's plateau spans >= 14 days, so it is protected.
        hi_span = max(hi_times) - min(hi_times)
        if not (interleaved or (best_gap > GAP_BIG and hi_span < 14.0)):
            break
        ta = [ta[i] for i in range(n) if i not in lo_set]
        ya = [ya[i] for i in range(n) if i not in lo_set]
    return ta, ya


def rolling_median(y, w=5):
    n = len(y)
    return [median(y[j:j + w]) for j in range(n)]


def classify(t, v):
    y = [math.log(x) for x in v]
    t, y = remove_glitches(t, y)
    ta, ya = split_floor(t, y)
    na = len(ta)
    if na < 15:
        return "insufficient_data", None
    if ta[-1] - ta[0] < 14.0:
        return "insufficient_data", None

    # --- scan for the first sustained departure -------------------------
    # Global robust noise scale from successive differences (stable even
    # when the pre-window is short; steps/rises barely move the median).
    diffs = [ya[i + 1] - ya[i] for i in range(na - 1)]
    sig = median([abs(d) for d in diffs]) / 0.954 if diffs else 0.0
    k_found = None
    k = 6
    while k <= na - 7:
        if ta[k - 1] - ta[0] < 10.0 or ta[-1] - ta[k] < 14.0:
            k += 1
            continue
        pre = ya[max(0, k - 30):k]
        if len(pre) < 12:
            k += 1
            continue
        m_pre = median(pre)
        # jump must clear an absolute floor, the baseline's own
        # variability (operating levels / noise can shift window medians)
        # and the global noise scale (many candidates -> strict)
        mad_pre = median([abs(x - m_pre) for x in pre])
        thr = max(SCAN_JUMP, 3.0 * mad_pre, 3.0 * sig)
        m_post = median(ya[k:k + 5])
        if m_post - m_pre > thr:
            # validate: elevation must last (rolling medians stay up)
            roll = rolling_median(ya[k:], 5)
            run = 0
            for r in roll:
                if r - m_pre > ELEV:
                    run += 1
                else:
                    break
            if run >= 3:
                k_found = k
                break
            # transient: skip past the brief elevation
            k += max(run, 1)
            continue
        k += 1

    if k_found is not None:
        k = k_found
        m_pre = median(ya[max(0, k - 30):k])
        # walk back to the first elevated reading (onset refinement)
        j = k
        while j > 0 and j > k - 8 and ya[j - 1] - m_pre > 0.12:
            j -= 1
        onset = ta[j]
        # --- classify post-onset trajectory by thirds (by time) --------
        post_t, post = ta[j:], ya[j:]
        m = len(post)
        third = max(1, m // 3)
        t0, t1 = post_t[0], post_t[-1]
        b1 = t0 + (t1 - t0) / 3.0
        b2 = t0 + 2.0 * (t1 - t0) / 3.0
        g1 = [post[i] for i in range(m) if post_t[i] < b1]
        g2 = [post[i] for i in range(m) if b1 <= post_t[i] < b2]
        g3 = [post[i] for i in range(m) if post_t[i] >= b2]
        if min(len(g1), len(g2), len(g3)) < 3:
            # a long gap empties a time third: fall back to count thirds
            g1 = post[:third]
            g2 = post[third:2 * third] if m >= 3 else g1
            g3 = post[-third:]
        med_first = median(g1)
        med_mid = median(g2)
        med_last = median(g3)
        peak = max(med_first, med_mid, med_last)
        # compare the end against the middle third: a finite ramp only
        # drags the first third down, while a real rise keeps climbing
        if med_last - med_mid > 0.15:
            return "sustained_rise", onset
        if peak - m_pre > 0.15:
            rec = (peak - med_last) / (peak - m_pre)
            if rec > 0.5 and med_last - m_pre < 0.35:
                return "spike_recovery", onset
        return "step_stable", onset

    # --- no confirmed change: rule C (end-only tail) --------------------
    m0 = median(ya[:10])
    j0 = na - 1
    while j0 >= 0 and ya[j0] - m0 > 0.15:
        j0 -= 1
    tail_n = na - 1 - j0
    if tail_n >= 2:
        first_tail = j0 + 1
        mid = 0.5 * (ta[j0] + ta[first_tail]) if j0 >= 0 else ta[0]
        span_after = ta[-1] - ta[first_tail]
        if tail_n <= 5:
            if ta[-1] - mid < 7.0:
                return "insufficient_data", None
        elif span_after < 14.0:
            return "insufficient_data", None
        elif median(ya[first_tail:]) - m0 > 0.15:
            return "sustained_rise", ta[first_tail]
    return "no_change", None


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as f:
            data = json.load(f)
        label, onset = classify(data["timestamps"], data["values"])
        if onset is not None:
            onset = min(max(onset, data["timestamps"][0]),
                        data["timestamps"][-1])
        out = {"label": label, "onset_time": onset}
        stem = name[:-3]
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as f:
            f.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
