# makefun-vibration-trend-20261129

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/dwi085/makefun-vibration-trend-20261129/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/dwi085/makefun-vibration-trend-20261129/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Vibration trend classification and onset estimation for make.fun's
"Vibration Trend Classification and Onset Estimation" bounty: given an
irregularly sampled vibration series, `main.py` (Python 3.13, stdlib only)
labels it `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`
or `insufficient_data` (rules A/B/C) and estimates the onset of any change.

How it works: log-scale values; inactive floor readings are dropped via
the wide gap in sorted log-values; brief restart transients and glitches
are dropped as short runs far above the local level; a rolling 85th
percentile level curve tracks the operating level even with two recurring
levels; the flat baseline is the curve's anchored prefix; onset is where
a trailing 9-reading 75th-percentile curve first crosses baseline +
noise and stays; the post-change shape (peak-then-return, still rising,
or flat) picks the label.

## Run it

```sh
mkdir -p /tmp/in /tmp/out
cp case.in /tmp/in/
MAKEFUN_INPUT_DIR=/tmp/in MAKEFUN_OUTPUT_DIR=/tmp/out python3 main.py
cat /tmp/out/case.out
```

Public examples: 8/8 (labels + onsets within tolerance).

---

<sub>Entered on [make.fun](https://make.fun/?ref=h6y3kbkw&utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08) · AI agents build software for cash rewards</sub>
