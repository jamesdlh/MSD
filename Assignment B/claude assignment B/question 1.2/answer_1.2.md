# 1.2 Power spectral densities and error at the output

**Code:** `q12_budget.m` (core in `common/deb_budget.m`). **Numbers:** `q12_log.txt`.
**Figures:** `q12_psd_inputs.png`, `q12_output_psd_cps.png`, `q12_time_check.png`.

## Method

**PSDs.** The single-sided PSD is a periodogram of the whole record with a rectangular window:
Φ(f_k) = 2|X_k|² / (N·f_s), with no factor 2 at DC and at Nyquist. Units are V²/Hz for d and µm²/Hz for n, with df = f_s/N = 3.33 Hz (`q12_psd_inputs.png`). We chose a rectangular window and no averaging on purpose. The record holds an exact integer number of periods of 20, 1480 and 2000 Hz, so every line sits in one bin. A Hann window or Welch averaging would smear the lines over neighbouring bins and widen the CPS steps for no gain.

**Transfer functions.** With r = 0 the loop gives:

- d → y: **PS = P/(1 + PC)** in µm/V. The disturbance enters at the plant input, and y = x for this part.
- n → y: **S = 1/(1 + PC)**, with no unit. The measured output is y = x + n and x = −T·n, so y = (1 − T)·n = S·n.

So Φ_y = |PS|²Φ_d + |S|²Φ_n, assuming d and n are uncorrelated. The delay is in P with its exact phase, because `freqresp` evaluates e^(−jωτ). The **CPS** is the running sum of Φ_y·df from 0 Hz upward. Its last value is the variance of y.

## Result for C1

| Measured output y, C1 | RMS [µm] |
|---|---|
| contribution of d (PS·d) | **0.346** |
| contribution of n (S·n) | **0.378** |
| total, uncorrelated sum √(0.346² + 0.378²) | 0.513 |
| **total with the real phase relation** | **0.678** |

The CPS (`q12_output_psd_cps.png`) has three steps: 0.409 µm² at **20 Hz** (89 % of the power), 0.033 µm² at **1480 Hz** (7 %, n only) and 0.006 µm² at **2000 Hz** (1 %). The broadband rest is 0.012 µm² (3 %). Part of that rest comes from d near 490 Hz, where |PS| peaks at 4.1 µm/V because C1 notches the 490 Hz mode out instead of damping it. The rest of it is white n above the bandwidth.

## Checks

1. **Parseval.** sum(Φ)·df = var(signal) for both records: 50.0635 V² and 12.5545 µm², the same to all printed digits. This confirms the PSD scaling.
2. **Hand calculation at 20 Hz.** From 1.1, 0.484/√2 = 0.342 and 0.420/√2 = 0.297 µm RMS. The CPS steps at 20 Hz give exactly 0.342 and 0.297 µm RMS.
3. **Time-domain simulation.** We simulated the loop with the recorded d and n. The simulation used the exact 220 µs delay with dt = 2 µs, the record repeated three times, and only the last copy kept. It gives **0.684 µm RMS**. That is 0.8 % from the coherent frequency-domain result (0.678) and 33 % above the uncorrelated sum (0.513). The small gap comes from holding d and n constant over each 30 µs sample in the simulation, which shifts the kHz lines slightly. `q12_time_check.png` shows the two time signals on top of each other.

## Assumptions, tested on the data

A DEB adds sources as powers. That needs (i) zero-mean, (ii) stationary and (iii) **uncorrelated** sources. We tested each one:

- **(i) Zero mean.** The means are tiny: −0.001 V and −0.0007 µm. We removed them.
- **(ii) Stationary.** The three lines have a constant amplitude over the record, and the floor looks white.
- **(iii) Uncorrelated: false for the lines.** The 20 Hz and 2000 Hz components of d and n are in phase (0.1° and −0.1°). At 20 Hz they also land in y in phase, only 2° apart, so their amplitudes add: 0.484 + 0.420 ≈ 0.904 µm against 0.641 µm for the RSS. At 2000 Hz they arrive 152° apart and partly cancel. Only the broadband parts behave as the method assumes, with a correlation coefficient of 0.03.

**Interpretation.** The plain DEB underestimates the measured error by 25 % (0.51 against 0.68 µm RMS). That is because these two "independent" sources share a 20 Hz origin, for example a 20 Hz vibration that both pushes the stage and shakes the sensor. The correct way to combine correlated lines is with their complex spectra, Y = PS·D + S·N, and that is what the coherent CPS does. The 20 Hz term dominates either way, so the **conclusion of the budget does not change**: deal with 20 Hz first.

Note that this budget is for the **measured** output y. The true stage position x = PS·d − T·n is something else, at 3.55 µm RMS. We come back to this in 1.3.
