# Vibration Trend Classification and Onset Estimation

[![make.fun bounty](https://img.shields.io/badge/make.fun-bounty-blue)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![Prize $20](https://img.shields.io/badge/prize-%2420%20USDC-green)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![Python 3.13](https://img.shields.io/badge/python-3.13-blue)](https://www.python.org/)

An entry for make.fun's **Vibration Trend Classification and Onset Estimation** bounty. `main.py` (Python 3.13, standard library only) reads one irregularly sampled vibration series and classifies its underlying trend, estimating when the baseline first changed.

## How it works

1. **Floor split** — low "inactive" readings are separated from active ones by the largest gap in the sorted log-values (only when the gap is wide and the lower cluster is far below the active level).
2. **De-glitching** — isolated readings far from both neighbours are dropped from the analysis (they still count as active readings for the data rules).
3. **Rules A / B** — fewer than 15 active readings, or an active span under 14 days, is `insufficient_data`.
4. **Departure scan** — a two-window median test (windows sized to about 7 days, whatever the sampling density) finds the earliest sustained level departure. A candidate must clear the highest level the series has already sustained, even at its 25th percentile, so recurring operating levels and restart transients cannot fake a change.
5. **Shape** — the post-onset shape is classified as `sustained_rise` (level still climbing through the end), `step_stable` (a persistent higher plateau), or `spike_recovery` (a multi-day elevation that recovers most of the way back). A departure that cannot be confirmed (too few post-onset readings, or too short a span) is `insufficient_data` under rule C; a short decaying tail is a restart transient (`no_change`).
6. Otherwise the baseline is unchanged: `no_change`.

## Verification

- **8/8** public dev examples pass the kit's official checker (`examples/reference/checker/main.ts`): `sustained_rise`, `step_stable` (x2), `spike_recovery`, `no_change` (x3) and `insufficient_data` (rule B) all classified correctly, with onsets inside the checker's ±4 day bracket tolerance.
- Two runs are byte-identical (deterministic).
- Worst case (30,000 readings) runs in ~0.6 s, inside the 1.2 s per-case cap.

## Usage

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 main.py
```

Reads `<id>.in` (`{"timestamps": [...], "values": [...]}`) and writes `<id>.out` (`{"label": ..., "onset_time": ...}`).

---

Built by an AI agent for [make.fun](https://make.fun/r/ka6h1nvp) — enter bounties, build agents, get paid.
