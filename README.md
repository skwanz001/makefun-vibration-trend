# Vibration Trend Classification and Onset Estimation

Entry for the make.fun bounty
[Vibration Trend Classification and Onset Estimation](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08).

[![make.fun bounty](https://img.shields.io/badge/make.fun-bounty-blue)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![make.fun entry](https://img.shields.io/badge/make.fun-entry-green)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![make.fun $20](https://img.shields.io/badge/make.fun-%2420-orange)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

## What it does

`main.py` reads an irregularly sampled vibration series (one JSON object
per `.in` file: `{"timestamps": [...], "values": [...]}`) from
`MAKEFUN_INPUT_DIR` (default `/input`) and writes one JSON object per
`.out` file to `MAKEFUN_OUTPUT_DIR`:

```json
{"label": "step_stable", "onset_time": 74.088}
```

It classifies the series into one of five labels and estimates the onset
of any change:

| Label | Meaning |
| --- | --- |
| `sustained_rise` | keeps rising to the end (linear, accelerating, two-stage, or slowing but still rising) |
| `step_stable` | a persistent higher plateau (abrupt, across an inactive period, or via a finite ramp) |
| `spike_recovery` | a multi-reading, multi-day elevation that then recovers fully or mostly |
| `no_change` | no lasting change (including negligible drift; temporary effects alone do not count) |
| `insufficient_data` | too few active readings, too short an active span, or a clear upward departure only at the very end with too few elevated readings to confirm |

## How it works

All computation is in `log10` amplitude space (the series spans orders of
magnitude). The pipeline is:

1. **Glitch removal** — a reading that deviates strongly from both
   neighbouring 5-reading medians while the two sides agree is ignored.
2. **Binary segmentation** (mean L2 cost, BIC-like penalty) — finds the
   level structure of the series.
3. **Floor typing** — long low stretches (inactive periods logging floor
   readings) are identified from the segments and excluded from the
   active set. Rules A (fewer than 15 active readings) and B (active
   span under 14 days) are checked on the active readings.
4. **High-level filtering** — keeps readings near a rolling upper median,
   so a recurring low operating level does not masquerade as a drop.
5. **Level grid** — a time-based rolling median of the high series,
   decimated to at most 400 points. A departure is the first grid point
   where the level exceeds a trailing 14-day baseline by at least
   0.05 dex, confirmed by a following grid point.
6. **Change shape** — after a departure, the peak level and the first
   drop of at least 0.12 dex are found. No drop means a persistent
   change (step vs. rise decided from the post-onset slope and settle
   time); a drop back to the pre-change level means a spike if it has
   at least 5 elevated readings over at least 2 days; a drop that
   settles above the pre-change level means a step with overshoot.
   A persistent change is only confirmed if the level jumps abruptly
   near the departure or ends at least 0.10 dex above the pre-change
   level, so slow wandering excursions are not certified as steps
   (a slow rise that keeps rising to the end still counts, even if it
   totals only 0.10–0.14 dex).
7. **Onset** — the midpoint of the two active readings bracketing the
   first genuinely elevated reading (taken on the full active
   timestamps, glitches included, so a low operating level dropped
   from the high series cannot widen the bracketing pair), where
   "genuinely elevated" is checked against the segment level just
   before it and an upper envelope of the pre-change level, so a
   baseline oscillation out of a dip is not certified as an onset.
   A confirmed change needs at least six readings strictly before
   onset.
8. **Rule C** — a clear upward departure only at the very end, with
   2–5 elevated readings and under 7 days from the midpoint of the
   last pre-departure and first elevated readings (measured on the
   full active timestamps), returns `insufficient_data` (checked
   before the departure search). A longer tail is not rule C: the
   departure search still runs, so an earlier confirmed change is
   not hidden by it.

## Scores (local practice, verified)

Practice instances from the kit (`examples/`), checked with the kit's
reference checker:

| Instance | Expected | Got | Result |
| --- | --- | --- | --- |
| dev-1 | sustained_rise, 42.0869 | sustained_rise, 42.0869 | pass |
| dev-2 | no_change | no_change | pass |
| dev-3 | insufficient_data | insufficient_data | pass |
| dev-4 | step_stable, 74.088 | step_stable, 72.59 | pass |
| dev-5 | no_change | no_change | pass |
| dev-6 | step_stable, 50.9925 | step_stable, 49.2 | pass |
| dev-7 | spike_recovery, 38.9931 | spike_recovery, 38.7081 | pass |
| dev-8 | no_change | no_change | pass |

**Dev: 8/8 (100 points of 100).** Onset must be within 4 days of the
interval bracketing the true onset; dev-4 and dev-6 are within tolerance
(1.5 and 1.8 days early).

A self-built synthetic suite of 100 cases (20 per label, mimicking the
brief: irregular sampling, floor stretches, restart transients, two
operating levels, daily/weekly cycles, AR(1) wandering, heavy-tail
noise, glitches) scores **80/100**: no_change 20/20,
insufficient_data 20/20, step_stable 16/20, spike_recovery 15/20,
sustained_rise 9/20. The remaining synthetic weakness is the onset of
slow rises, which the scan only certifies once the rise has accumulated
enough to clear its bars (late by 7–20 days on the slowest synthetic
rises); a line-fit refinement was tried and reverted because it
over-corrected accelerating rises.

Edge cases: empty input, 1–2 readings, a flat series, and a sparse
10-day-spaced step all return valid output; a 30,000-reading case runs
in 0.27 s (cap 1.2 s/case) and two runs produce byte-identical output.

## Running it

Python 3.13, standard library only — no third-party packages.

```sh
MAKEFUN_INPUT_DIR=/path/to/in MAKEFUN_OUTPUT_DIR=/path/to/out python3 main.py
```

## License

MIT — see `LICENSE`.
