# 1.3 Design C2(s), compare it with C1(s) and decide what to do next

**Code:** `q13_c2.m` (C2 in `common/c2_design.m`). **Numbers:** `q13_log.txt`.
**Figures:** `q13_sensitivities.png`, `q13_ratio_zoom.png`, `q13_cps_compare.png`.

## Design

The target is |PS| at 20 Hz at least 5× smaller. Below the crossover |L| ≫ 1, so |PS| ≈ |P|/|L|, and we need about 5× more loop gain at 20 Hz.

**Prediction.** An extra integrator raises the gain at every low frequency, but it also costs phase at the 238 Hz crossover. A narrow anti-notch puts the gain only where the disturbance is. C1 already uses max|S| = 1.478 of the allowed 1.5, so we expected the noise limit, not the phase margin, to decide between them. We tried both (`q13_log.txt`):

| Option | Reduction at 20 Hz | PM | max\|S\| | All requirements met |
|---|---|---|---|---|
| extra integrator, zero at 40 Hz | 2.2× | 56° | 1.526 | no |
| extra integrator, zero at 80 Hz | 4.0× | 47° | 1.600 | no |
| anti-notch, ζz = 1.0, depth 8 | 8.0× | 57° | 1.520 | no |
| **anti-notch, ζz = 0.3, depth 8** | **8.0×** | **63°** | **1.489** | **yes** |

The prediction held: every extra integrator breaks the 1.5 limit before it reaches 5×.

We chose **C2 = C1 · A(s)**, with A(s) = (s² + 2·0.3·ω₀s + ω₀²) / (s² + 2·0.0375·ω₀s + ω₀²) and ω₀ = 2π·20 rad/s. The gain at 20 Hz is ζz/ζp = 8. We took 8 and not exactly 5 to keep a margin if the disturbance frequency drifts.

## Requirements rechecked (exact delay)

| Requirement | C1 | C2 | Limit |
|---|---|---|---|
| crossover | 238.2 Hz | 238.5 Hz | |
| GM | 11.64 dB | 11.55 dB | ≥ 6 dB |
| PM | 65.8° | 63.2° | ≥ 30° |
| MM = max\|S\| | 3.40 dB | 3.46 dB | ≤ 6 dB |
| noise-to-output max\|S\| | 1.478 | 1.489 | < 1.5 |
| \|PS(20 Hz)\| | 0.0484 µm/V | 0.00605 µm/V | **8.0× smaller** |

Both closed loops are stable. We checked that with a 10th-order Padé approximation, used only for the pole check; all margins above use the exact delay.

## Comparison with the CPS (`q13_cps_compare.png`)

| Measured y [µm RMS] | C1 | C2 |
|---|---|---|
| d only | 0.346 | 0.068 |
| n only | 0.378 | 0.237 |
| total (coherent) | **0.678** | **0.240** |

| CPS step [µm²] | C1 | C2 |
|---|---|---|
| 20 Hz | 0.409 | **0.006** |
| 1480 Hz | 0.033 | 0.033 |
| 2000 Hz | 0.006 | 0.006 |
| broadband rest | 0.012 | 0.012 |

The 20 Hz step almost disappears and nothing else moves, so the RMS drops by 2.8×. Two things explain this:

- **Both 20 Hz terms shrink.** In y both are divided by |1 + L|: d through PS = P·S, and n through S. So the n-part at 20 Hz shrinks 8× as well, not only the d-part.
- **The other steps don't move.** They are at 1480 and 2000 Hz and in the broadband part, where |S| ≈ 1. The anti-notch doesn't change the loop there.

After C2 the largest term is **sensor noise at 1480 Hz (0.033 µm², 58 % of the remaining power)**, followed by the white noise above the bandwidth.

## Where the improvement is paid for

- **Waterbed effect.** |S| rises by up to 4 % above about 45 Hz (`q13_ratio_zoom.png`), the peak of |S| goes from 1.478 to 1.489, and PM drops 2.6°. These are small prices because the anti-notch is narrow.
- **Narrowness.** The reduction is only ≥ 5× between about 19 and 21 Hz. At 18 Hz or 22 Hz it falls to 3×. If the disturbance frequency drifts, we lose the gain (see also 1.4).
- **Actuator effort.** |C| is about 8× larger at 20 Hz, so the controller now pushes the 20 Hz disturbance back almost fully.

## Limits of the budget, and what to do next

The budget is for the **measured** output. The true stage position x = PS·d − T·n is **3.54 µm RMS for both C1 and C2**. At 20 Hz |T| = 1.000, so the stage follows the 5 µm sensor error exactly. The measured error looks small because the loop makes y follow a wrong sensor. Feedback can never separate a real motion from a sensor error at the same frequency.

| Measure | Term it removes | Price |
|---|---|---|
| **Better sensor, or remove the 20 Hz pick-up at its source** | n at 20 Hz (the 3.5 µm real error), n at 1480 and 2000 Hz, and the white floor | hardware (cost, mounting, cabling) |
| Notch or low-pass the sensor signal at 1480 / 2000 Hz | 1480 and 2000 Hz n-steps in y | phase lag in the loop, so robustness; a low-pass near 1.5 kHz would cost PM |
| Disturbance feedforward from a measurement of d | d at 20 and 2000 Hz in x and y | extra sensor (hardware), and it depends on a good model of P |
| Damp the 490 Hz mode (mechanical or active damping) instead of notching it | the d-hump near 490 Hz in the broadband rest (\|PS\| = 4.1 µm/V) | hardware or a more complex controller |
| More bandwidth | n and d between 20 and 240 Hz | needs more phase, which the 220 µs delay doesn't have; raises max\|S\| above 1.5, so noise and robustness |

**What we would do first:** fix the sensor (better sensor, shielding, or removing the 20 Hz pick-up). The budget says the measured error is now dominated by sensor terms (1480 Hz, 2000 Hz, white). The stage-position check says the largest real error, 3.5 µm, is also a sensor term, and no controller can remove it. Further controller tuning would only polish a number that doesn't describe where the stage really is.
