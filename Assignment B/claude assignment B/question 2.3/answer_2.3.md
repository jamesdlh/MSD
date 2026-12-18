# 2.3 What if the delay estimate is wrong?

**Code:** `q23_mismatch.m`. **Numbers:** `q23_log.txt`. **Figures:** `q23_mismatch.png`, `q23_sweep.png`.

## Reasoning

With an advance τ_a on a plant with delay τ, the reference-to-error function becomes

e/r = S · (1 − P₀F · e^(−jωΔτ)),  with Δτ = τ − τ_a.

If we advance by 0.18 ms on the 0.22 ms plant, **40 µs of delay is left uncompensated**. Where P₀F ≈ 1:

|1 − e^(−jωΔτ)| = 2 sin(ωΔτ/2) ≈ ωΔτ.

So the extra error:

- **grows in proportion to frequency.** It is −40 dB at about 40 Hz and −20 dB at about 400 Hz, before the feedback (S) suppresses part of it. Slow references hardly notice the mistake, fast ones do.
- **grows in proportion to the speed of the reference.** In the time domain the stage now lags by an extra 40 µs, so e ≈ Δτ·ṙ during the move. It is zero when r stands still, and largest where ṙ is largest. A step or fast move suffers, a slow scan doesn't.
- **is signed.** Too little advance (180 µs) leaves the output *late*. Too much advance makes it *early*, with a lead error of the same size.

## Simulation (1 ms, 10 µm minimum-jerk move, C1 + F, `q23_mismatch.png`)

| Advance | max\|e\| | RMS e (10 ms window) |
|---|---|---|
| none | 4.68 µm | 1.22 µm |
| **180 µs (wrong estimate)** | **2.21 µm** | 0.56 µm |
| 220 µs (true delay) | 1.67 µm | 0.41 µm |
| 260 µs (over-estimate) | 1.14 µm | 0.26 µm |

The 40 µs under-estimate costs 0.54 µm of extra peak error, about 33 % more than with the right advance. The estimate Δτ·max(ṙ) = 40 µs · 18.75 µm/ms = 0.75 µm is an upper bound, because the feedback removes part of it. Even with the wrong estimate, time advancing still beats no advance by a factor 2.

**How it depends on the reference:**

| Move time T_m | max\|e\| at 180 µs | max\|e\| at 220 µs | extra |
|---|---|---|---|
| 0.6 ms | 3.18 µm | 2.69 µm | 0.49 µm |
| 1 ms | 2.21 µm | 1.67 µm | 0.54 µm |
| 2 ms | 0.93 µm | 0.66 µm | 0.27 µm |
| 5 ms | 0.20 µm | 0.14 µm | 0.06 µm |

Slower moves have a lower ṙ, so the mismatch matters less, as the reasoning predicts. For the 0.6 ms move the extra error is slightly smaller than for 1 ms, because the feedback error dominates there.

## Unexpected result: an over-estimate helps

The 260 µs advance is *better* than the true 220 µs. The sweep (`q23_sweep.png`) finds the **lowest error at τ_a = 320 µs** (peak 0.49 µm, RMS 0.12 µm). That equals the plant delay (220 µs) plus the lag of the two 3 kHz low-pass filters in F (2/ω_LP = 106 µs). F is itself a lagging approximation of P₀⁻¹, so the "right" advance is the total lag of P·F, not only the plant delay. This is what the lecture meant by extending the time advance for the phase lag of the low-pass filter. Against this optimum, the 180 µs estimate is 140 µs short, and that is why its error is clearly visible.

## Check by hand at 100 Hz

|S(100 Hz)| = 0.415 and |1 − e^(−j·2π·100·40e−6)| = 2 sin(π·100·40e−6) = 0.0251, so the mismatch should add about 0.415 × 0.0251 = **0.0104** to |e/r|. The exact frequency-response values are 0.0347 (180 µs) and 0.0243 (220 µs). Their difference is **0.0104**, so the hand calculation and the exact calculation agree.

## Conclusion

A delay error leaves part of the delay in the reference path. The resulting tracking error grows with frequency (≈ ωΔτ) and with the reference speed (≈ Δτ·ṙ). It is zero in standstill, so settling accuracy is not affected, only accuracy *during* the move. Identify the delay well, for example from the phase of a measured FRF. Better still, tune the advance on the total lag of P·F, which for our F is about 320 µs.
