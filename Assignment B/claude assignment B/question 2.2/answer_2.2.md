# 2.2 Compare three structures

**Code:** `q22_structures.m`. **Numbers:** `q22_log.txt`. **Figures:** `q22_step.png`, `q22_sensitivities.png`.

We simulated three structures, all with feedback C1 and the exact 220 µs delay (time step 1 µs, so the delay is exactly 220 steps):

- **(a)** feedback only;
- **(b)** feedback + the Assignment A feedforward F;
- **(c)** feedback + F with a 220 µs time advance.

All three get the same reference: a minimum-jerk move from 0 to 10 µm in 1 ms, starting at t = 1 ms. A raw step can't be used with feedforward, because it would ask about 650 V of F (see 2.1). For (a) we also show the raw step.

**Prediction.** The feedforward sits outside the loop, so the loop L = C1·P, and with it all sensitivities, margins, disturbance rejection and noise, will be identical in the three cases. Only the reference-to-error behaviour will change. (b) should track better than (a) but still lag by 220 µs, and (c) should track best.

## 1. Step response

| Structure | rise time 10–90 % | settling 2 % (from the start of the move) | overshoot | max\|e\| | max\|f\| | max\|u\| |
|---|---|---|---|---|---|---|
| (a) FB only, raw step | 0.68 ms | 1.33 ms | 1.5 % | 10.0 µm | — | 27.3 V |
| (a) FB only, min-jerk | 0.87 ms | 1.91 ms | 0.2 % | 8.07 µm | — | 17.4 V |
| (b) FB + FF | 0.42 ms | 2.19 ms | **33.8 %** | 4.68 µm | 17.4 V | 20.9 V |
| (c) FB + FF + advance | 0.52 ms | 1.92 ms | 13.0 % | **1.67 µm** | 17.4 V | 18.9 V |

The reference itself rises in 0.51 ms.

- **(a)** is smooth but slow. Without feedforward the feedback only acts once there is an error, so y lags r by about 0.6 ms during the move (max|e| 8.1 µm).
- **(b)** rises fastest, but it **overshoots 34 %**. F pushes the stage along r, but 220 µs late. Meanwhile the feedback has seen a large positive error and its integrator has charged up. When the delayed feedforward arrives, the two add and y overshoots. Feedforward without delay compensation fights the feedback.
- **(c)** follows the reference closely: it rises like r itself, and its peak error is 2.8× smaller than in (b). The remaining 13 % overshoot comes from the same mechanism on a smaller scale. The 106 µs lag of F's low-pass filters is not yet compensated (see 2.3: with a 320 µs advance the peak error drops to 0.49 µm).
- **(b) and (c)** show a small 2.1 kHz ringing after the move, about 0.1 µm. F doesn't cancel the 2144 Hz mode, and C1 only notches it out of the loop. It doesn't damp it.

**Actuator limit.** The feedforward stays at 17.4 V in (b) and (c), and the total controller output u = f + C1·e stays below 21 V. That is within the 30 V limit in all cases.

## 2. Frequency response of the sensitivities (`q22_sensitivities.png`)

S, T, PS and CS are **identical** for (a), (b) and (c), as predicted. They all depend only on C1·P, and F is not part of the loop. Feedforward changes one function: reference → error.

| f | (a) S | (b) S(1 − PF) | (c) S(1 − P₀F) |
|---|---|---|---|
| 10 Hz | 0.042 | 0.00083 | 0.00025 |
| 100 Hz | 0.41 | 0.082 | 0.024 |
| 500 Hz | 1.44 | 1.35 | 0.43 |

In (b), 1 − PF = 1 − P₀F·e^(−jωτ) ≈ jωτ is limited by the delay. In (c) only the much smaller mismatch 1 − P₀F is left. That is why (c) is 3× to 4× better at every frequency in the table.

## 3. Stability margins

They are the same for all three: **GM 11.6 dB, PM 65.8°, MM 3.4 dB (max|S| 1.48), crossover 238 Hz.** The closed-loop poles are the roots of 1 + C1·P. F only adds its own stable poles, a double pole at −2π·3000 rad/s. Time advancing is applied to the *reference signal*, not inside the loop, so it can't destabilise anything.

## Disturbance rejection and noise attenuation

**They do not change.** The d → y path is PS, and the n → y and n → x paths are S and T. These are the same closed-loop functions in all three structures. Feedforward acts on r only. It "knows" nothing about d and n, and it doesn't change the loop gain.

**In the Part 1 situation** the reference is zero, so f = F·r = 0. The budget of 1.2 is unchanged, at **0.678 µm RMS with or without feedforward, advanced or not.** Feedforward only removes the S·r term of the budget, and that term doesn't exist when r = 0. Reducing the d term would need a *disturbance* feedforward from a measurement of d. Reducing the n terms needs a better sensor (see 1.3).
