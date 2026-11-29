# BUILD.md — Vibration Trend Classification and Onset Estimation

Competition: `u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08`
("Vibration Trend Classification and Onset Estimation", prize $20).
Entry: `main.py` (Python 3.13, standard library only), MIT `LICENSE`,
`.makefun/owner.json`. Built 2026-11-29. **Build only — not bundled,
submitted, or pushed** (stage 1 of a two-phase flow; bundling/submission
happens in a later round).

## Approach

Everything runs in log-amplitude space, so the classifier is scale free.

1. **Inactive floor removal.** Long runs of readings below a threshold are
   idle-floor readings and are removed from the active set; isolated low
   readings stay (glitches, timestamps still count). Threshold is p75/10,
   raised to the midpoint of the largest log-gap when that gap cleanly
   splits a tiny idle cluster from a short active tail (guards: low-cluster
   median < 0.25, high/low ratio ≥ 3x, and the high cluster has < 15
   readings or spans < 14 days, so a big step is never mistaken for floor).
2. **Smoothed upper level.** 80th percentile of log values in a ±5 day
   window (plus a ±2 day window for short events). It tracks the high
   operating level, so daily/weekly cycles, glitches and restart transients
   do not move it. Windows widen until they hold ≥ 7 readings; series are
   decimated to ~2000 points so n=30000 stays fast.
3. **Baseline + trailing baseline.** Baseline = median of the smoothed
   series over the first 40% of points, shrunk to the first 20% when that
   is much lower (sparse sampling can let the 40% window cross a change).
   Trailing baseline = median over the 30-to-14 days before each point, so
   slow drift is not mistaken for a change. A departure is a sustained
   rise of the smoothed level above both baselines by > 0.13 in log
   (~+14%), measured as the median of 5 consecutive sig values.
4. **Onset refinement.** First time the median of 3 consecutive raw
   readings exceeds baseline + 0.13, searching at most 3 days before the
   smoothed region starts (a noise excursion a few days earlier cannot
   hijack the onset). A brief, decaying elevation is a restart transient
   and is discarded; a sustained departure that cannot be confirmed is
   `insufficient_data` (rule C / ambiguous zone). Confirmation: ≥ 6
   readings spanning ≥ 10 days strictly before onset, ≥ 7 spanning ≥ 14
   days at/after onset.
5. **Slow-rise lag correction** (applied before classification). The
   median-of-3 fires only once the level has risen 0.13 above baseline,
   which is late for slow rises. Subtract 0.13 / (local early-post slope),
   capped at 25 days, measured over a short window just after the detected
   onset (sqrt/two-stage rises are fast early and would otherwise be
   over-corrected). Only when the level at the detected onset is near the
   threshold (a step jumps far past it) and the level is still rising at
   the end. Confirmation is re-checked with the corrected onset, falling
   back to the uncorrected one.
6. **Classification of a confirmed change.** Spike when the level recovers
   most of the way back to baseline, judged on raw percentiles — peak =
   median of the three largest post-onset readings (smoothing understates
   spike peaks and a sparse spike hides below the 95th percentile), late =
   80th percentile of the last 14 days; spike if peak−base > 0.20 and
   late−base < 0.4 × (peak−base). Otherwise sustained rise if the level is
   still climbing at the end (end slope × 14 d > 0.05, or mid-to-late rise
   > 0.25 with a non-negative end slope), else step.

Deterministic: no randomness, no wall-clock use. Output is exactly the two
keys `label` and `onset_time`; `onset_time` is null for every non-change
label.

## Public examples (kit's own checker, `examples/reference/checker/main.ts`)

| case | expected | got | onset (got / ref) | result | time |
|---|---|---|---|---|---|
| dev-1 | sustained_rise | sustained_rise | 42.0244 / 42.0869 | PASS | 43 ms |
| dev-2 | no_change | no_change | null | PASS | 41 ms |
| dev-3 | insufficient_data | insufficient_data | null | PASS | 39 ms |
| dev-4 | step_stable | step_stable | 74.0255 / 74.088 | PASS | 40 ms |
| dev-5 | no_change | no_change | null | PASS | 40 ms |
| dev-6 | step_stable | step_stable | 50.07 / 50.9925 | PASS | 41 ms |
| dev-7 | spike_recovery | spike_recovery | 38 / 38.9931 | PASS | 40 ms |
| dev-8 | no_change | no_change | null | PASS | 41 ms |

**8/8 passed** with the kit's checker (run via `/tmp/vib-test/run_dev.py`,
which executes the entry's `main.py` per case with `MAKEFUN_INPUT_DIR` /
`MAKEFUN_OUTPUT_DIR` and grades the output).

## Synthetic stress test (own generator, not the kit's)

A generator mimicking the observed patterns (spans 60–120 d, bases 0.25–80,
noise σ 0.03–0.08 with AR(1) ρ 0–0.6, drift ±0.12, cycles ratio 1–10x with
period 1–4 d, inactive stretches, transients, glitches, end bursts; steps
1.2–5x with 0–5 d ramps, rises 2–8x in lin/exp/two-stage/sqrt shapes,
spikes 1.8–3x for 3–6 d, dense spike readings; validity checked on active
readings). 20 cases per label, 3 seeds:

| seed | sustained_rise | step_stable | spike_recovery | no_change | insufficient_data | total |
|---|---|---|---|---|---|---|
| 1 | 11/20 | 13/20 | 20/20 | 19/20 | 19/20 | 82/100 |
| 2 | 13/20 | 15/20 | 20/20 | 18/20 | 18/20 | 84/100 |
| 3 | 9/20 | 13/20 | 17/20 | 18/20 | 16/20 | 73/100 |

Average ≈ 80/100. Remaining failures are concentrated in the generator's
hardest corners: very slow rises (slope ~0.005–0.01 log/day, onset found
5–12 days late because the trailing baseline tracks the rise), 1.2x steps
near the 0.13 threshold, and a few missed steps/rises where the departure
never crosses the threshold. Spike and insufficient_data handling are
strong (17–20/20 per seed).

## Timing (per-case cap 1.2 s)

- Public examples: ~39–43 ms each.
- n = 30000, step + daily cycle over 3650 d: 70 ms.
- n = 30000, dense, 90 d span, no change: 157 ms.
- Repeat runs produce byte-identical output (deterministic).

## Files in this entry

- `main.py` — the entry (stdlib only).
- `LICENSE` — MIT.
- `.makefun/owner.json` — `{"wallet": "BaBStLSXxkAQJ5JL6BiM11w79XVqZeKS8Faphem6hjcs"}`.

Nothing was bundled, submitted, or pushed to GitHub in this stage.
