# 1.1 Look before you compute, and predict

**Code:** `q11_signals.m` (uses `common/setup_msd2.m`). **Numbers:** `q11_log.txt`.
**Figures:** `q11_time.png`, `q11_spectrum.png`, `q11_sensitivities.png`.

Carried over from Assignment A without changes: C1(s) = 2600/s · notch(490 Hz) · notch(2144 Hz), from question 2.5 of Assignment A. With the exact delay it still meets every requirement (GM 11.6 dB, PM 65.8°, MM 3.4 dB, max|S| = 1.478 < 1.5), so we found no flaw to fix.

## Signals

Figure `q11_time.png` shows both 0.3 s records (10 000 samples, Ts = 30 µs). Both look like a slow sine with small fast noise on top. In the bottom panel we removed the 20 Hz sine. Its zoom on the first 5 ms shows a regular kHz pattern in the rest, plus noise.

The amplitude spectrum (`q11_spectrum.png`) has a frequency resolution of 3.33 Hz. All three lines sit exactly on a bin, so the spectrum has no leakage. The dominant components are:

| f [Hz] | d [V] | n [µm] | phase of n relative to d |
|---|---|---|---|
| 20 | **10.00** | **5.00** | 0.1° |
| 1480 | 0.008 | 0.248 | 4.9° |
| 2000 | 0.195 | 0.125 | −0.1° |
| broadband (white) | 0.100 V RMS | 0.099 µm RMS | not correlated |

A first observation for the budget: at 20 Hz and at 2000 Hz the components of d and n are **in phase**. They are not independent signals there. We test this further in 1.2.

## Prediction (made before any PSD was computed)

The measured output is y = PS·d + S·n with r = 0. We read |S| and |PS| of C1 at each line (`q11_sensitivities.png`) and multiplied by the amplitude:

| f [Hz] | \|S\| | \|PS\| [µm/V] | amplitude in y from d | amplitude in y from n |
|---|---|---|---|---|
| 20 | 0.084 | 0.0484 | **0.484 µm** | **0.420 µm** |
| 1480 | 1.04 | 0.023 | 0.0002 µm | 0.258 µm |
| 2000 | 1.20 | 0.237 | 0.046 µm | 0.150 µm |

**Prediction:** the **20 Hz** components will dominate the RMS of the measured error, with **d and n about equally large** (0.48 µm against 0.42 µm amplitude). We expect this for three reasons:

- **20 Hz is far below the 238 Hz crossover.** The loop suppresses both sources there by about a factor 12. The sources are 25 to 50 times larger at 20 Hz than at any other line, though, so 20 Hz still wins.
- **Above the crossover |S| is about 1.** The 1480 Hz noise line therefore passes straight into y. It should be the second-largest term, at about 0.26/√2 = 0.18 µm RMS.
- **d at 1480 Hz hardly matters.** |PS| there sits in the dip between the two notches.
- **The broadband noise floor of n** passes with |S| ≈ 1 above the bandwidth. It should add roughly 0.1 µm RMS.

If d and n were uncorrelated, we would expect a total of about √(0.344² + 0.364² + 0.1²) ≈ 0.51 µm RMS. The in-phase 20 Hz lines make us expect a **larger** total, because the two contributions can add as amplitudes and not as powers. Question 1.2 checks how much larger.

## Check against 1.2

The CPS in 1.2 confirms the prediction. The 20 Hz step holds 89 % of the error power, and 1480 Hz comes second with 7 %. The CPS steps of d and n at 20 Hz match our hand values exactly (0.342 and 0.297 µm RMS).

One part of the prediction was wrong in size. With the real phases the total is 0.68 µm RMS, not the 0.51 µm of the uncorrelated sum. In y the d-part and the n-part at 20 Hz are only 2° apart. That happens because PS = P·S and P has almost no phase at 20 Hz, so the two parts add almost fully.
