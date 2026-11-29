# Vibration Trend Classification and Onset Estimation

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Humaedi95/vibration-trend-classification/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Humaedi95/vibration-trend-classification/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Classifies a vibration amplitude series and estimates when its baseline
first departs: `sustained_rise`, `step_stable`, `spike_recovery`,
`no_change`, or `insufficient_data` (rules A/B/C from the bounty brief).

## How it works

All analysis runs in log-amplitude with robust medians:

1. **Floor removal** — inactive periods log a low floor cluster, split
   off by its large multiplicative gap from the active readings.
2. **Insufficient data (A/B)** — fewer than 15 active readings, or an
   active span under 14 days.
3. **Change search** — a constant+constant least-squares split scan
   (prefix sums, O(n)) plus a dedicated peak scan for brief spikes,
   which the split scan alone cannot place.
4. **Shape** — a spike needs one elevated episode (≥4 readings, ≥2
   days) plus recovery toward baseline; otherwise late-vs-middle
   post-change level separates a sustained rise from a stable step.
5. **Onset** — threshold crossing at 60% of the change, a line
   back-extrapolation for long ramps, and a sequential noise-adaptive
   scan for gradual rises. Confirmed changes need ≥6 pre-onset
   readings spanning ≥10 days and ≥7 post-onset readings spanning
   ≥14 days; a departure confined to the very end is insufficient
   data (rule C).

## Usage

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 main.py
```

Reads one JSON line `{"timestamps": [...], "values": [...]}` per `.in`
file and writes `{"label": ..., "onset_time": ...}` to the matching
`.out` file. Python 3.13 standard library only, no network, well
under the 1.2 s per-case cap (about 0.2 s at n = 30000).

## Tests

The 8 public dev examples pass 8/8 (exact labels, onsets within the
±4-day tolerance), plus synthetic edge cases for rules A/B/C, restart
transients, glitches, recurring levels, ramps, and unconfirmable
early steps.
