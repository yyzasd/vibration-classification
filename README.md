# Vibration Trend Classification and Onset Estimation

[![make.fun](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![make.fun](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/yyzasd/vibration-classification/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![make.fun](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/yyzasd/vibration-classification/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Entry for the [make.fun bounty](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08):
given a vibration amplitude series (timestamps in elapsed days, positive
values), infer the trend and estimate when the baseline first departs.

## Approach

`main.py` (Python 3.13, standard library only, deterministic) works in log
space, since the changes are multiplicative:

1. **Glitch removal** — a reading far from the medians of its neighbours
   on both sides, while those neighbours agree, is an isolated sensor
   glitch and is dropped.
2. **Floor split** — inactive periods log very low floor readings. The
   largest gap between sorted log values splits them off, accepted only
   when the low group is a minority, far below the upper group's median,
   and either time-interleaved with the active readings or a long
   inactive head whose active tail is too short to confirm a change.
3. **Rules A/B** — fewer than 15 active readings, or an active span under
   14 days, means `insufficient_data`.
4. **Departure scan** — the median of the next 5 readings is compared
   with the median of the previous 30; a jump clearing an absolute floor,
   3× the pre-window MAD, and 3× a global robust noise scale (MAD of
   successive differences) signals a departure. Brief elevations are
   skipped as restart transients.
5. **Classification** — the post-onset trajectory is split into time
   thirds: still climbing at the end is `sustained_rise`; a peak that
   recovers most of the way toward the pre-change baseline is
   `spike_recovery`; otherwise `step_stable`.
6. **Rule C** — with no confirmed change, an end-only tail of 2–5
   elevated readings within 7 days of the departure midpoint is
   `insufficient_data`; otherwise `no_change`.

Onset is the first elevated reading at the detected departure, refined
by walking back while readings stay elevated.

## Validation

All 8 public examples pass the kit's own checker (`examples/reference/checker`):

| case | label | onset (got / reference) |
| ---- | ----- | ----------------------- |
| dev-1 | sustained_rise | 42.15 / 42.09 |
| dev-2 | no_change | — |
| dev-3 | insufficient_data | — |
| dev-4 | step_stable | 73.78 / 74.09 |
| dev-5 | no_change | — |
| dev-6 | step_stable | 49.70 / 50.99 |
| dev-7 | spike_recovery | 38.00 / 38.99 |
| dev-8 | no_change | — |

A synthetic 30,000-point case runs in well under the 1.2 s cap.

## Usage

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 main.py
```

Each `<id>.in` (one JSON line with `timestamps` and `values`) produces
`<id>.out` with `{"label": ..., "onset_time": ...}`.
