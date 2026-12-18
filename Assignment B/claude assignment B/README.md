# Claude worked solution, MSD Assignment B (Dynamic error budgeting and time advancing)

Every question has its own folder with the MATLAB script, the figures, a log with all printed numbers, and `answer_X.Y.md` with the written answer.
Run everything with `run_all.m`, or run a question script on its own. MATLAB R2026b with the Control System and Signal Processing Toolboxes.

| Folder | What is in it |
|---|---|
| `common/` | `setup_msd2.m` (plant with exact 220 µs delay, C1 and F from Assignment A, the DEB records), `margins_msd2.m` (GM, PM, MM, max\|S\| with the exact delay), `deb_budget.m` (PSDs, CPS, RMS), `c2_design.m` (C2), `mjref.m` (minimum-jerk reference), figure helpers |
| `data/` | the plant files and `MSD2026_Signals_for_DEB.mat` |
| `question 1.1` – `question 2.3` | script, figures, log, answer |

## Carried over from Assignment A

- C1 = 2600/s · notch(490 Hz, 0.1 → 3000 Hz, 0.3) · notch(2144 Hz, 0.02 → 0.3). This is the final design of Assignment A, question 2.5.
- F = (1/K0)(s²/ω0² + 2·0.1·s/ω0 + 1)/(s/(2π·3000) + 1)². This is the feedforward of question 2.4.
- No flaw found, so nothing changed. C1 still meets GM ≥ 6 dB, PM ≥ 30°, MM ≤ 6 dB and max|S| < 1.5.

## How the delay is handled

Every frequency-domain number uses `freqresp`, which evaluates the exact e^(−jωτ). Time simulations use `lsim` with the exact delay, on a 1 µs or 2 µs grid so that 220 µs is a whole number of steps. A Padé approximation (10th order) is used in one place only, to confirm closed-loop stability in 1.3. It is not used for any reported number.

## Main results

| Q | Result |
|---|---|
| 1.1 | d = 10 V sine at 20 Hz + 0.2 V at 2 kHz + white noise. n = 5 µm sine at 20 Hz + 0.25 µm at 1480 Hz + 0.125 µm at 2 kHz + white noise. The 20 Hz lines of d and n are in phase. Prediction: 20 Hz dominates, with d and n about equal. |
| 1.2 | Measured error with C1: d 0.346 µm, n 0.378 µm, total **0.678 µm RMS**. The 20 Hz step holds 89 % of the power. The uncorrelated-source assumption fails for the lines and would give 0.513 µm. Checked with Parseval (exact), a time simulation (0.684 µm) and a hand calculation at 20 Hz. |
| 1.3 | C2 = C1 × anti-notch at 20 Hz, 8× less \|PS\| there. All requirements still met (max\|S\| 1.489 < 1.5). Measured error **0.240 µm RMS**. Next step: the sensor, because the true stage error is 3.5 µm RMS from the 20 Hz sensor noise, which the loop follows. |
| 1.4 | Triangle = odd harmonics. C2 reduces the RMS of x only 2×, and the peak not at all (0.98×). The harmonics carry 95 % of the remaining error. |
| 2.1 | e^(+sτ) is non-causal. Time-advanced FF f = F·r(t + 220 µs). 30 V is reached at a 0.557 ms move. Peak error of a 1 ms move: 4.68 → **1.67 µm**. |
| 2.2 | Margins, S, T, PS and CS are identical for (a), (b) and (c). FF without advance overshoots 34 %, with advance 13 %. The d and n budget is unchanged (r = 0). |
| 2.3 | 180 µs advance: +0.54 µm peak error; the error grows with frequency (ωΔτ) and with ṙ. Best advance is **320 µs** = delay + low-pass lag of F. |

## Note on the units

The plant maps u (V) to y (µm), as in the Assignment B text. Assignment A called the output "V". The numbers are the same.
