# MSD Assignment 1 Part A: worked solution

*Closed-loop system identification and precision motion control of the PI nanopositioner.*
Every number below comes from a script in this folder. The log file is named
for each question, so you can check every claim. How to run: see [README.md](README.md).

> AI-generated reference (Claude). Check every result yourself before using any of it,
> and keep your own reflection about **your own** work (see the brief, Section 6).

**Contents**
* [Part 1: Closed-loop system identification](#part-1--closed-loop-system-identification)
  [1.1](#11-why-identify-in-closed-loop) ·
  [1.2](#12-what-do-the-measured-signals-tell-you) ·
  [1.3](#13-estimating-the-frequency-responses-and-how-far-to-trust-them) ·
  [1.4](#14-find-the-plant-and-the-controller-and-judge-how-reliable-they-are) ·
  [1.5](#15-what-the-plant-tells-you-physically-and-two-what-if-questions) ·
  [1.6](#16-what-is-inside-the-controller)
* [Part 2: System dynamics and control design](#part-2--system-dynamics-and-control-design)
  [2.1](#21-understand-the-design-plant) ·
  [2.2](#22-design-the-feedback-controller-for-maximum-bandwidth) ·
  [2.3](#23-what-it-means-in-the-time-domain) ·
  [2.4](#24-feedforward-and-what-it-changes-in-the-loop) ·
  [2.5](#25-practical-limits-and-your-final-design)
* [Summary of the final design](#summary-of-the-final-design)

---

## Part 1 – Closed-loop system identification

### Notation (Figure 2a)

```
            d                n
            |                |
 r --(+)-e-> C --u-->(+)--> P --->(+)---+---> y
      ^ -                                |
      |__________________________________|
```

* `r` reference, `e = r − y` error, `u` controller output (amplifier input), `y` measured position.
* `S = 1/(1+PC)` sensitivity, `T = PC/(1+PC)` complementary sensitivity.
* With `d = n = 0`: **e = S·r, u = C·S·r, y = T·r**.

---

### 1.1 Why identify in closed loop?

**Answer.** On this stage an open-loop test is either impossible to keep in range or
gives a model of the wrong operating condition. A closed-loop test solves both problems.
In return, the identification method has to deal with feedback.

**Reasons that are specific to this nanopositioner**

1. **Tiny travel, one-sided voltage range.** The stage moves only ~100 µm,
   and the actuator voltage is specified between −1 and 10 V. A piezo also
   **creeps and drifts**: in open loop, a constant offset voltage does not hold a
   constant position. Exciting it around a working point in open loop for
   15 s would slowly walk the stage away, against an end stop or into the
   forbidden negative-voltage region (negative voltage can depolarise the piezo).
   The integrator in the controller holds the mean position. In the data,
   mean(y) = mean(r) = 0.49 V ([q12_log](results/q12_log.txt)).
2. **Hysteresis (amplitude dependent).** Q1.2 shows a hysteresis loop of
   ~11 % of the voltage range, even at 1 Hz. Open loop, the stage would follow
   a distorted, offset path. Feedback suppresses this nonlinearity below the
   bandwidth. The stage then moves on the *commanded* trajectory with the *same*
   amplitude at which it is used, so the identified frequency response describes the
   operating condition that matters.
3. **A very lightly damped resonance.** The plant has a resonance near 716 Hz
   with damping ζ ≈ 0.008 (Q1.5): a peak of ~+25 dB. An open-loop sweep at a level
   that is useful at low frequency would make the stage move ~20× more at
   716 Hz. That is a risk for the flexures, the travel range and the amplifier current.
   In closed loop, the notch in the controller keeps the drive low there (|CS| ≈ −30 dB).
4. **One experiment gives both P and C.** The controller is implemented in the
   E-712 and is not exactly known. From r, e, u and y we identify both (Q1.4, Q1.6).

**What closed-loop identification makes harder (why you cannot just divide y by u)**

* **Correlation through feedback.** The sensor noise n enters y, then e, and so u.
  So u is *correlated with the noise*, and the "open-loop" estimate S_uy/S_uu is
  biased (in the worst case towards −1/C). The fix is to use the external
  signal r as the input of every estimate (indirect method, Q1.4). r is uncorrelated
  with n and d.
* **Limited excitation where the controller is small.** Around the controller notch
  (600–900 Hz) u is only ~0.03 V, about 1 quantisation step of the logged u
  (0.039 V), so the signal-to-noise ratio and the coherence are low there (Q1.3).
  At low frequency |S| is tiny (−40 dB at 2 Hz), so e is small and C = CS/S has a small denominator.
* **Data mismatch with the spec.** u goes down to −1.56 V although the spec says ≥ −1 V
  (11.5 % of the samples, [q12_log](results/q12_log.txt)). We do not treat −1 V as a hard
  clip, but a large signal could reach real limits and make the loop nonlinear.

---

### 1.2 What do the measured signals tell you?

**What we did** ([part1/q12_signals.m](part1/q12_signals.m), [log](results/q12_log.txt))
1. Plotted r and y, and made a spectrogram (time–frequency picture) of r.
2. Found where the sweeps restart and fitted the sweep speed.
3. Zoomed into one sweep at 20 Hz, 100 Hz, 700 Hz and 3 kHz.
4. Plotted y against u during the slow 1 Hz part, which shows the hysteresis.

![overview](figures/q12_overview.png)

**What kind of signal is r?**

| part | time | content |
|---|---|---|
| 1 | 0 – 2.21 s | slow **sine of 1.00 Hz**, amplitude 1 V around 0.5 V (r between −0.5 and 1.5 V) |
| 2 | 2.21 – 15.2 s | **10 repeated logarithmic sweeps (chirps)**, each 1.40 s long, from ~1 Hz up to ~9.5 kHz, at 2.8 decades per second, with the same 1 V amplitude and 0.5 V offset |

Why this is a good excitation:
* A **log sweep** spends the same time in every *decade*, so 1–10 Hz gets as much
  attention as 1–10 kHz. That suits a Bode plot.
* It has a **constant, known amplitude**, so the stage moves the same amount at
  every frequency where |T| ≈ 1. That keeps hysteresis and other amplitude effects similar.
  Its crest factor is low (√2), so you get much energy without large peaks.
* **Repeating** it 10 times gives averages. That lowers the random error of the FRF
  estimate and lets us compare the first and second half of the data (Q1.4).
* The **slow sine** part shows the quasi-static behaviour (hysteresis, static gain, offset) directly.
* Limitation: above ~9.5 kHz r has no power, so nothing can be identified there.

![zoom](figures/q12_sweep_zoom.png)

**Features of the response that say something about the dynamics** (all from the data)

| observation | what it tells us |
|---|---|
| 20 Hz: y ≈ r (ratio 1.09, 3° lag) | the loop tracks well at low frequency (integral action) |
| ~100 Hz: y is **25 % larger** than r and lags 49° | closed-loop peaking: \|T\| > 1 near the bandwidth, so the phase margin is limited |
| ~700 Hz: y is only 0.14× r and nearly in anti-phase | above the bandwidth; the controller has a notch here, and a resonance is nearby |
| even during the 1 Hz part, e carries a **~700 Hz ripple** (rms 0.043 V, peak 0.16 V; the 1 Hz sine itself would leave only ~0.005 V of error) | a lightly damped mode near 700 Hz that is excited by noise and is not well damped by the loop |
| y vs u at 1 Hz is a **loop**, not a line (width 0.30 V = 11 % of the u range) | **hysteresis** of the piezo (below) |
| y ≈ 0.72·u + 0.35 V (static) | static gain 0.72 V/V and an offset: to reach y = −0.5 V the controller needs u = −1.18 V, which explains why u < −1 V in the data |

![hysteresis](figures/q12_hysteresis.png)

**What if the reference amplitude were 5× larger (±5 V instead of ±1 V)?**

*Facts from the data (scaled linearly):*
* u now spans −1.56 … 2.00 V (3.6 V peak-to-peak). Five times the swing would need
  about −8.7 … 9.1 V (**17.8 V peak-to-peak**), but the specified range −1 … 10 V is only 11 V wide.
* y now reaches 1.85 V because of the ~25 % peaking near 100 Hz. 5× would be ~13 V peak-to-peak.

*Hypotheses (not testable with this data set):*
1. **Actuator limit / saturation.** With the same 0.5 V offset, the negative half-wave alone
   needs u ≈ −7 V, far below −1 V. Even with the offset moved to mid-range the swing does
   not fit in 11 V. The amplifier would clip, and the error would grow and wind up the
   integrator (integrator wind-up gives large overshoot after the clip).
2. **Travel.** If the output scaling is ~10 µm per volt, ±5 V means 100 µm peak-to-peak.
   That is the entire stage stroke, so it would touch the ends.
3. **Bigger hysteresis.** Piezo hysteresis grows with amplitude: the loop width (now ~11 %)
   would grow. The effective gain and phase at low frequency would then change, and the
   identified linear model would no longer hold. Feedback still suppresses it below the
   bandwidth, but not near the bandwidth.
4. **Amplifier current / slew rate.** The piezo current is i = C·du/dt. At kHz frequencies,
   5× the amplitude needs 5× the current. Amplifier current limits and the R–C time
   constant would turn the response into a slew-rate-limited (non-sinusoidal) one, and
   the piezo would heat up (power ∝ C·V²·f).

**Conclusion.** You cannot just multiply the response by 5. The experiment would
probably run into the voltage range first, then the travel, with a changed (larger)
hysteresis. To test at larger amplitude, lower the sweep's upper frequency and re-centre the offset.

---

### 1.3 Estimating the frequency responses, and how far to trust them

**What we did** ([part1/q13_frf.m](part1/q13_frf.m), [log](results/q13_log.txt))
1. Removed the mean of every signal. r has a 0.5 V offset, and with a Hann window that DC power leaks into the lowest bins.
2. Estimated `H = S_xy / S_xx` (MATLAB `tfestimate`, H1 estimator) from r to e, u and y,
   plus the coherence (`mscohere`).
3. Used the **whole record** (15.2 s, 507 229 samples).

**Settings**

| | setting A | setting B (main) |
|---|---|---|
| sampling | Ts = 30 µs, fs = 33 333 Hz, Nyquist 16 667 Hz | same |
| window | Hann, 4 096 samples (0.12 s) | Hann, 32 768 samples (0.98 s) |
| overlap / nfft | 50 % / 4 096 | 50 % / 32 768 |
| frequency resolution Δf | **8.1 Hz** | **1.0 Hz** |
| number of averages | **246** | **29** |
| useful range | 8 Hz – 9.5 kHz | 1 Hz – 9.5 kHz (r has no power above the sweep end, ~9.5 kHz) |

![frf](figures/q13_frf.png)

**What each response means physically**

| response | what it is | what we see |
|---|---|---|
| r → e = **S** | how much of the reference is *not* followed (also how much output disturbance remains) | −40 dB at 2 Hz rising +23 dB/decade (one integrator in the loop); 0 dB at 97 Hz; peak **+3.5 dB at 714 Hz** = the measured modulus margin (distance 0.66 to −1) |
| r → u = **CS** | how much amplifier voltage the reference needs | ≈ +3 dB at low frequency (= 1/P(0): you need 1.4 V per volt of position); deep dip at ~730 Hz (the controller notch); back to ~−4 dB at 4–6 kHz |
| r → y = **T** | how well the position follows the reference | 0 dB up to ~30 Hz, **+1.9 dB peak near 100 Hz** (the peaking seen in Q1.2), −3 dB at **~175 Hz**; resonance at 714 Hz; sharp dip/peak at ~960/1005 Hz; very small above 4 kHz |

**Comparing the two settings** (most useful view):

![compare](figures/q13_compare.png)

* **Resolution vs variance.** A has 8× coarser resolution but 8× more averages.
  * At the **resonance** (left), the peak is only ~11 Hz wide (2ζf₀, Q1.5). A
    (Δf = 8 Hz) cannot resolve it and gives a **lower** peak: |T| −7.7 dB vs −5.0 dB for B,
    and the plant peak in Q1.4 is 21.6 dB vs 24.2 dB. The peak *frequency* agrees within
    2 Hz (716 vs 714 Hz). So the frequency is trustworthy, but the **peak height is
    uncertain by at least ~3 dB**.
  * The **random error** (from the coherence, ε = √(1−γ²)/(|γ|√(2n_avg))) in 600–900 Hz
    is ε ≈ 0.05 for A versus 0.14 for B. A is smoother there, but that does
    **not** make it more correct: it is smoother partly because it averages over the narrow peak (bias).
* **Low frequency** (right). A's lowest bin (8 Hz) is spoiled by leakage of the
  1 Hz sine into the Hann main lobe: coherence 0.48, and |S| is 5 dB too low. B
  resolves down to 1–2 Hz with coherence > 0.85.

**How far to trust which features**

| frequency range | coherence (S, CS, T) | trust |
|---|---|---|
| 1 – 544 Hz | > 0.8 (mostly > 0.95) | **good**: ε < 1–4 % |
| 550 – 1150 Hz | **T and CS drop to 0.3–0.5** | **poor**: resonance frequency OK, peak height and phase uncertain. Cause: u is only ~1 quantisation step here, and the lightly damped mode is excited by noise (the 700 Hz ripple of Q1.2), which adds power to y that is not correlated with r |
| 1.2 – 4.3 kHz | > 0.8 | good |
| 4.3 – 9.5 kHz | T < 0.4 | y is mostly sensor noise / quantisation; T and P are unreliable (CS is still fine) |
| > 9.5 kHz | – | no excitation, nothing can be said |

---

### 1.4 Find the plant and the controller, and judge how reliable they are

**Derivation** (Figure 2a, d = 0, and noise uncorrelated with r):

```
 T  = PC/(1+PC),   CS = C/(1+PC),   S = 1/(1+PC)
 T / CS = P        ->  P(jω) = H_ry(jω) / H_ru(jω)
 CS / S = C        ->  C(jω) = H_ru(jω) / H_re(jω)
 T / S  = PC = L   ->  L(jω) = H_ry(jω) / H_re(jω)
```

**Assumptions needed**
1. The loop is linear and time-invariant around the operating point (small hysteresis, no clipping).
2. r is external and **uncorrelated with n and d**. This is why every response is estimated *from r*.
3. The measured e is really r − y. Checked: rms(e − (r − y)) = 0.011 V, versus rms(e) = 0.52 V.
4. The logged u is the real amplifier input. Its coarse resolution (0.039 V) only adds noise.

**What we did** ([part1/q14_plant_controller.m](part1/q14_plant_controller.m), [log](results/q14_log.txt)):
divided the responses for both settings, propagated the random error
(ε_P ≈ √(ε_T² + ε_CS²)), and greyed out every point where a coherence is < 0.8.

![P and C](figures/q14_plant_controller.png)

**Results (setting B)**
* **Plant**: |P| = 0.70 (−3.0 dB) and flat up to ~300 Hz; phase −5° at 2 Hz, −16° at 100 Hz,
  −33° at 300 Hz; resonance at **716–718 Hz**; dip/peak pair at ~960/1005 Hz; more
  modes at 1.9–2.6 kHz; roll-off above.
* **Controller**: −22 dB/decade with ≈ −90° at low frequency (integrator), a deep dip
  (−36 dB) at ~733 Hz with a fast phase jump to +54° (notch), then rising to a
  plateau of ≈ −4 dB at 4–6 kHz.

**How reliable is this? (Using the comparison of Q1.3)**
* Where all coherences are > 0.8, the two window settings give the same |P| within
  **0.15 dB** (median). In 600–900 Hz the difference grows to 0.5 dB (max 1.8 dB),
  and the resonance peak differs by 2.6 dB between A and B.
* **Small denominators.**
  * P = T/CS. Around 600–900 Hz, CS is tiny (−25 to −36 dB, the controller notch).
    A small error in CS becomes a large error in P. That is exactly the
    resonance region, so the **peak height of P is the least reliable number** we have.
  * C = CS/S. At low frequency S is tiny (−40 dB at 2 Hz), so C is sensitive to
    noise on e (coherence 0.85 at 2 Hz). Above ~5 Hz this is fine.
  * Above ~4.3 kHz, T is noise-dominated, so **P is unreliable there**, while C stays fine (S ≈ 1, CS large).
* **Correlated signals.** These ratios are only unbiased because r is the input of every
  estimate. Noise is not averaged out by "dividing y by u".

**Checks** ([q14_checks](figures/q14_checks.png)):

![checks](figures/q14_checks.png)

1. **Independent data**: P from the first half of the record (t < 9.23 s) versus the second half.
   Median difference 0.29 dB (95 % of the points within 1.2 dB) where the coherence is good,
   and up to 2.2 dB in 650–850 Hz. This is a real check: different data, same method.
   It shows the random error, **not** a bias that both halves share.
2. **Naive estimate** y/u (S_uy/S_uu): it agrees with the indirect estimate within
   0.8 dB everywhere, which means r-driven motion dominates the noise in this
   experiment. This shows the bias is small *for this data set*. It does not prove that
   the naive method is valid.
3. What is **not** a validation: computing T back as PC/(1+PC) from the estimated P and C
   gives T again by construction. That only checks the algebra.

---

### 1.5 What the plant tells you physically, and two "what if" questions

**What we did** ([part1/q15_physics.m](part1/q15_physics.m), [log](results/q15_log.txt))
1. Listed the features automatically: peaks, dips, low-frequency gain and phase.
2. Measured the slope of the phase at high frequency (only a delay keeps lowering the
   phase linearly with frequency).
3. Fitted a simple physical model on the trusted part 2–900 Hz:

```
 P_model(s) = K · ω0²/(s² + 2ζω0 s + ω0²) · 1/(1 + s/ω_RC) · e^(−sτ) · e^(−jφ_h)
              spring + moving mass         amplifier R + piezo C   delay    hysteresis
```

![model](figures/q15_model_fit.png)

**Features and their likely physical cause**

| feature (from data) | likely cause (Figure 1) | how well supported? |
|---|---|---|
| flat gain 0.70 V/V below ~300 Hz | **stiffness line**: flexures + piezo act as a spring, so position ∝ force ∝ voltage | **strong**: flat, phase near 0 |
| constant **phase lag of 5–7° at 2–20 Hz** | **hysteresis** of the piezo: a rate-independent loop acts like a constant phase lag (a 250 µs delay would give only 0.2–1.8°) | **strong**: the y–u loop of Q1.2 shows the same thing directly |
| resonance **716–722 Hz**, damping ζ ≈ 0.008 (half-power width 11 Hz) | **first suspension mode**: moving platform + payload mass on the flexure/piezo stiffness, f₀ = (1/2π)√(k/m) | **strong** for the frequency; peak height ±3 dB (Q1.3) |
| dip/peak pair ~959/1005 Hz, more pairs at 1.9–2.6 kHz | **higher modes**: tilting/rocking of the platform, piezo or frame modes. A dip before a peak (anti-resonance first) means actuator and sensor "see" them in the same direction (collocated-like) | **weak**: which mode is which cannot be determined from one sensor |
| phase falling linearly at high frequency: **~240–300 µs** | **delay**: sampling and computation (≥ 1 sample = 30 µs), sensor electronics filters, amplifier | **strong** that there is a delay; its exact value is uncertain (nearby modes add phase) |
| extra phase lag at 100–700 Hz with an **unexpectedly flat magnitude** (no +1.7 dB rise at 300 Hz that one mode alone would give) | **either** the amplifier-R / piezo-C low-pass (the fit puts its corner at ~540 Hz) **or** delay plus something that flattens the magnitude (creep that raises the low-frequency gain, residues of higher modes) | **ambiguous** (below) |

**What the data can NOT separate.**
The best fit on 2–900 Hz gives f_RC = 542 Hz and τ = 0 (median error 4 %). But that
model predicts only −18° of phase change between 1.2 and 4.25 kHz, while the data show
−293°. So the model misses ~250 µs of delay that is clearly there. If we force the RC corner to
other values, the fit trades delay, damping and f₀ against each other (log table).
**Conclusion:** the data prove a lag around 0.5 kHz plus a delay of ~0.25 ms. Whether
the lag is the amplifier RC pole, a sensor filter or part of the delay cannot be decided from this
frequency response alone.

**What-if predictions** (based on the fitted model; [figure](figures/q15_whatif.png))

![whatif](figures/q15_whatif.png)

**(i) Payload mass doubled.** Physics: ω₀ = √(k/m). The stiffness k does not change, so
the **DC gain does not change**. The damping *coefficient* c stays the same, so
ζ = c/(2√(km)) **drops**. Assumption: the payload is a fraction β of the moving mass (unknown).

| β (payload share of moving mass) | new f₀ | new ζ | resonance peak |
|---|---|---|---|
| 0.5 (payload = rest of the stage) | 722 → **589 Hz** (÷√1.5) | 0.0078 → 0.0063 | +1.8 dB higher |
| 1.0 (payload dominates, upper bound) | 722 → **511 Hz** (÷√2) | 0.0078 → 0.0055 | +3.0 dB higher |

Above the resonance the mass line drops by up to 6 dB. The −180° phase drop moves
down in frequency, closer to the cross-over (~110 Hz). The controller notch (~740 Hz) no
longer sits on the resonance, so the closed loop would lose margin. **Retune the notch.**
The higher modes may also shift, depending on how the payload is attached.

**(ii) Amplifier resistance R halved.** Physics: the amplifier output resistance R in series
with the piezo capacitance C forms a first-order low-pass, V_piezo/V_amp = 1/(1 + sRC), with
f_RC = 1/(2πRC). Halving R **doubles f_RC**. The DC gain and the mechanical resonance
do not change.

| scenario | what changes |
|---|---|
| (a) the ~540 Hz lag IS the RC pole | corner 542 → 1085 Hz: **+5° at 100 Hz, +13.5° at 300 Hz, +19° and +3.8 dB at 1 kHz**. Less phase lag near the cross-over, so more phase margin or more bandwidth is possible |
| (b) the lag is mainly delay; the RC corner is far up (example 5 kHz) | corner 5 → 10 kHz: only +5.6° at 1 kHz. Hardly visible in the control band |

Side effect in both cases: the amplifier must deliver **more peak current** (i = C·du/dt
with a faster RC charge), which can hit its current limit at large high-frequency amplitudes.

---

### 1.6 What is inside the controller?

**What we did** ([part1/q16_controller.m](part1/q16_controller.m), [log](results/q16_log.txt)):
read the features from the estimated C, then fitted three candidate structures built from course elements.

![controller](figures/q16_controller.png)

| feature in the estimated C | element | plant problem it deals with |
|---|---|---|
| −22 dB/decade and −88…−94° below 10 Hz | **integrator** (I-action) | creep, drift, hysteresis and offsets: they are low-frequency disturbances, and the integrator removes static error (holds the mean position, Q1.1) |
| the phase does not stay at −90° but returns towards 0° above ~150 Hz; the fit needs a zero at ~150 Hz (the I-only fit is 25× worse) | **PI**: integrator + proportional part, k_p ≈ 1.7 | gives the stiffness-like (flat) plant a −20 dB/decade loop near the cross-over with enough phase margin |
| deep dip (−36 dB) at ~733–741 Hz, narrow zero pair (ζ_z ≈ 0.09) | **notch** | the lightly damped plant resonance at ~716 Hz. Without it, \|L\| would exceed 0 dB at the resonance |
| extra lag of up to −22° around 100 Hz **and** phase lead (+54°) above the dip; the denominator of the fitted notch is very damped (ζ_p ≈ 3.8 → real poles at ~67 Hz and ~3.7 kHz) | a **wide notch** (or a notch plus a lag/low-pass combination) | stops the resonance; a wide notch is robust to small shifts of the resonance, at the cost of some phase near the bandwidth |
| phase keeps dropping above 6 kHz: slope ≈ 27 µs ≈ **one sample (30 µs)** | **computation delay** of the digital controller, or a high-frequency low-pass | inherent to the implementation, or noise filtering |

Fitted structure C1 = PI · notch · delay: k_i = 1593, f_PI = 149 Hz, notch zeros 741 Hz,
τ = 15 µs. Median error 6 %.
**Measured loop** L = T/S: cross-over **112 Hz**, PM **50°**, gain margin ≥ 17.5 dB in the
trusted band. The resonance region is too noisy to read a gain margin there.
max|S| is **3.5 dB** read directly from the measured S (Q1.3), or 3.9 dB via 1/(1+T/S).
The two differ because the measured S + T is not exactly 1 in the noisy 700 Hz region.
So the measured modulus margin is ≈ 0.64–0.67.

**What cannot be determined uniquely from the frequency response alone**
* **Delay versus low-pass.** C1 (PI·notch·delay) and C2 (PI·notch·first-order low-pass at 6 kHz)
  fit **equally well** (cost ratio 0.71). Within 9.5 kHz they look the same.
* **How the elements are split.** Only the product is measured. A "wide notch" with real
  poles at 67 Hz and 3.7 kHz is the same frequency response as "lag filter + notch + low-pass".
  The gain split between the PI and the filters is also not unique.
* **Implementation.** Discrete versus continuous, the discretisation method (Tustin warping),
  and anti-windup or saturation logic are invisible in a small-signal frequency response.
* **Outside the measured band** (below 1 Hz, above 9.5 kHz) nothing is known: for example,
  whether the integrator is ideal or a leaky one with a very low corner.

---

## Part 2 – System dynamics and control design

Plant: `MSD2026_Plant_tf.mat`, identical to the CSV version (largest difference 0.0).
It is converted to zero-pole-gain form, which is numerically safe because the polynomial
coefficients go up to 10⁷⁰. The **220 µs input delay is kept exact** everywhere.
The requirements are only checked on this model, not on the measured system of Part 1
(the two are different systems).

### 2.1 Understand the design plant

**What we did** ([part2/q21_plant.m](part2/q21_plant.m), [log](results/q21_log.txt)):
listed every pole and zero as a frequency and damping, plotted the Bode diagram with
and without the delay, and made a phase budget.

![plant](figures/q21_plant.png)

| element | frequency | damping | what the transfer function shows | plausible physical cause |
|---|---|---|---|---|
| DC gain 0.575 (−4.8 dB) | – | – | flat below ~200 Hz | stiffness line: flexure + piezo spring |
| complex **pole pair** | **490 Hz** | 0.10 | peak **+13.9 dB** above DC, phase −180° | first suspension mode: platform + payload on the flexure/piezo stiffness |
| real zero | 1000 Hz | – | +45° at 1 kHz | not clear: could be a feed-through / fitting artefact, or part of the electrical path |
| real pole | 1378 Hz | – | −36° at 1 kHz | amplifier output resistance R × piezo capacitance C (1/2πRC) |
| zero pair / pole pair | 1532 / **2144 Hz** | 0.07 / **0.02** | anti-resonance, then a sharp peak **+2.1 dB above** the DC level | a second, lightly damped mechanical mode (anti-resonance first: collocated-like) |
| zero pair / pole pair | 2615 / 2740 Hz | 0.01 / 0.03 | almost cancel each other: a small dip/peak | a mode that the sensor hardly sees (for example a rocking or frame mode) |
| real pole | 4000 Hz | – | −14° at 1 kHz | sensor electronics / anti-aliasing filter |
| **delay** | 220 µs | – | **−79° per kHz**, unlimited | sampling + computation + electronics |
| relative degree 3 | – | – | −60 dB/decade at high frequency | – |

**Phase budget** (how much phase each element costs):

| f [Hz] | delay | 490 Hz mode | 1378 Hz pole | 1000 Hz zero | rest | **total** |
|---|---|---|---|---|---|---|
| 100 | −7.9 | −2.4 | −4.2 | +5.7 | −1.1 | **−9.9** |
| 200 | −15.8 | −5.6 | −8.3 | +11.3 | −2.2 | **−20.6** |
| 300 | −23.8 | −11.1 | −12.3 | +16.7 | −3.2 | **−33.7** |
| 400 | −31.7 | −26.1 | −16.2 | +21.8 | −4.2 | **−56.4** |
| 500 | −39.6 | −101.4 | −19.9 | +26.6 | −5.2 | **−139.6** |
| 1000 | −79.2 | −172.7 | −36.0 | +45.0 | −7.3 | **−250.1** |

**What mainly limits the bandwidth**
1. **The 490 Hz resonance** is the *first* limit. With a simple integrator controller
   (−90°), the loop phase reaches −180° where the plant phase is −90°, at **457 Hz**,
   right on the +14 dB peak. That kills the gain margin and limits the cross-over to ~50 Hz (Q2.2).
   A notch can remove the peak.
2. **The 220 µs delay** is the *final* limit, because no causal controller can give its phase back.
   Even with the resonance removed completely, the remaining plant phase reaches −90° at
   **1064 Hz**. The best possible integrator loop with this delay (and the RC pole/zero)
   reaches only **~450–505 Hz** cross-over at MM = 6 dB (computed in Q2.2).
3. **The 2144 Hz mode** (ζ = 0.02, peak above the DC level) becomes the limit as soon as the
   controller gain at high frequency is raised (Q2.2, design C).

*Shown by the transfer function vs plausible cause:* the poles, zeros and delay are facts of the
model. The mechanical or electrical cause in the last column is an interpretation (for
example, the 1000 Hz zero has no obvious physical cause).

---

### 2.2 Design the feedback controller for maximum bandwidth

**Requirements and definitions**
* GM ≥ 6 dB, PM ≥ 30°, and the **modulus margin requirement MM ≤ 6 dB**.
* **Modulus margin (definition used):** MM = min over ω of |1 + L(jω)| = the shortest
  distance from the Nyquist curve to −1 = 1/max|S(jω)|. "MM ≤ 6 dB" means **max|S| ≤ 6 dB**
  (|S| ≤ 2), i.e. a distance of at least **0.5**.
  **Computation:** S = 1/(1+L) on 40 000 log-spaced frequencies from 1 Hz to 20 kHz,
  with the exact delay, then take the maximum.
* **Bandwidth** = cross-over frequency f_c (|L| = 1). We also report where |T| drops below −3 dB.
* Extra condition: the loop must have **one** cross-over only (no resonance poking above 0 dB
  later) and must be closed-loop stable (checked with a Padé(10) model).

**Method: let the computer push the gain** ([part2/q22_feedback.m](part2/q22_feedback.m), [log](results/q22_log.txt)).
For every candidate controller *shape*, the helper `maxGain` finds the largest gain that still
meets **all** requirements, by bisection. Then we compare the shapes:

| design | controller | best f_c |
|---|---|---|
| A | integrator k/s | **52 Hz**: the 490 Hz peak sets the GM |
| B | + notch at 490 Hz (zeros on the plant poles) | **165 Hz**: the notch poles add phase lag below 490 Hz |
| C | + **skewed** notch (poles moved up to f_p) | **279 Hz** (f_p = 1200 Hz): more gain at high frequency lifts the 2144 Hz mode above 0 dB |
| D | C + notch at 2144 Hz | **375 Hz** (f_p = 2500 Hz, ζ_p = 0.3) |
| bound | integrator + delay only (everything else perfectly cancelled) | 505 Hz |
| bound | integrator + delay + 1000/1378/4000 Hz zero/poles | 454 Hz |

![design steps](figures/q22_design_steps.png)

The final design reaches **83 % of the bound** set by the delay and the electrical poles.
The remaining gap to the bounds is 80–130 Hz. Closing it would need even more cancellation
(for example of the 1378 Hz pole) and therefore even more high-frequency gain.

**Final controller (Q2.2)**

```
 C(s) = 4080/s · N1(s) · N2(s)

         s²/ω_z² + 2·0.1·s/ω_z + 1                     ω_z = 2π·490 Hz   (zeros = plant resonance)
 N1(s) = ---------------------------   skewed notch     ω_p = 2π·2500 Hz, ζ_p = 0.3
         s²/ω_p² + 2·0.3·s/ω_p + 1

         s²/ω₂² + 2·0.02·s/ω₂ + 1                      ω₂ = 2π·2144 Hz   (zeros = 2nd plant mode)
 N2(s) = ---------------------------   notch
         s²/ω₂² + 2·0.3·s/ω₂ + 1
```

| result | value | requirement |
|---|---|---|
| bandwidth f_c | **375.6 Hz** | as high as possible |
| phase margin | **50.5°** | ≥ 30° ✔ |
| gain margin | **7.2 dB** (phase −180° at 819 Hz) | ≥ 6 dB ✔ |
| max\|S\| (modulus margin) | **5.99 dB** at 661 Hz, distance **0.501** | ≤ 6 dB ✔ (this is the active limit) |
| \|T\| peak | 1.93 dB | – |
| \|T\| −3 dB | 852 Hz | – |
| cross-check (`allmargin`, Padé 10) | GM 7.2 dB, PM 50.5° | same ✔ |

![bode](figures/q22_bode.png)
![nyquist](figures/q22_nyquist.png)
![S and T](figures/q22_sensitivity.png)

**Why each element, and what it does physically**
* **Integrator k/s.** The plant is stiffness-like (flat) below the resonance. An integrator
  makes the loop −20 dB/decade and −90°, the ideal loop shape at cross-over. It removes static
  error, so creep, hysteresis and drift are rejected at low frequency. It is like a
  "spring that keeps getting stiffer the longer the error lasts".
* **Skewed notch N1** (zeros on the 490 Hz poles). It removes the resonance peak from the loop.
  An ordinary notch (poles at 490 Hz too) costs a lot of **phase lag below 490 Hz**, which is
  exactly where the cross-over must be (design B: 165 Hz). Moving its poles up to 2.5 kHz
  removes most of that lag, so the cross-over can go up to 376 Hz. Physically, the controller
  "replaces" the light 490 Hz resonance by a well-damped one at 2.5 kHz.
* **Notch N2** (2144 Hz). The skewed notch raises the controller gain above 490 Hz by
  (2500/490)² = 26 (**+28 dB**). That lifts the 2144 Hz mode above 0 dB (design C fails).
  N2 cuts it out so the gain can stay high.

**The most important trade-off: bandwidth versus robustness (and noise).**
The bandwidth comes from **exact pole–zero cancellation** of a lightly damped resonance.
If the real resonance moves by only **−5 %** (466 Hz), the same controller gives PM 22° and
max|S| 11.8 dB, which fails the requirements. At +5 % it gives max|S| 7.3 dB, which also fails.
A design that keeps all margins for 466–514 Hz reaches only **219 Hz** (−42 %).
The +28 dB of high-frequency controller gain also amplifies sensor noise into u.
More complexity gives more bandwidth on the nominal model, but less robustness.

**Made-up Nyquist curve: GM and PM fine, modulus margin not**

![made-up](figures/q22_madeup_nyquist.png)

The curve crosses the unit circle at −128° (PM = 52°) and the negative real axis at −0.45
(GM = 7 dB). Between those two points it bulges towards −1 and comes within **0.38** of it
(max|S| = 8.5 dB > 6 dB).
**Why GM and PM are not enough:** they measure the distance to −1 at only **two points**
(along the real axis and along the unit circle). The curve can come close to −1 *between*
those points: at a frequency where neither |L| = 1 nor ∠L = −180°. A simultaneous small gain
*and* phase error, or a resonance, then destabilises the loop. The modulus margin is
the distance at **all** frequencies, so it guarantees robustness to any combined gain/phase
error of less than 0.5, and it limits the peak of |S| (amplification of disturbances and noise).

---

### 2.3 What it means in the time domain

**What we did** ([part2/q23_step.m](part2/q23_step.m), [log](results/q23_log.txt)):
`T = feedback(C*P, 1)` with the **exact** delay (MATLAB keeps it as an internal delay),
`step`, and `stepinfo` (rise time 10–90 %, settling band 2 %).
Cross-check with a Padé(10) delay: same numbers, max difference 2·10⁻⁴.

![step](figures/q23_step.png)

| | value |
|---|---|
| dead time (nothing happens) | 220 µs (the delay) |
| rise time (10→90 %) | **390 µs** |
| overshoot | **24.4 %** (peak 1.24 at 1.05 ms) |
| settling time (2 %) | **2.61 ms** |

**How this relates to bandwidth and margins**
* **Rise time ↔ bandwidth.** t_r ≈ 0.35/f_bw with the closed-loop bandwidth (|T| −3 dB = 852 Hz)
  gives 411 µs, close to the 390 µs measured. A higher bandwidth means a faster rise.
  About half of the rise time is the 220 µs delay itself.
* **Overshoot ↔ margins.** PM = 50° suggests ~16 % for a 2nd-order loop. We get 24 %, because
  this loop is **not** 2nd-order: the modulus margin is at its limit (max|S| = 6 dB at 661 Hz)
  and |T| peaks at +1.9 dB. The kink in the first 0.5 ms is probably the controller's high
  gain above 1 kHz (skewed notch) acting through the delay.
* **Settling ↔ lightly damped closed-loop poles.** After the overshoot the response rings
  at the frequency where |S| peaks. The slowest closed-loop pole is the 490 Hz pole
  (ζ = 0.10, time constant 3.25 ms) that the notch **cancels but does not damp**. In T it is
  (nearly) cancelled by the notch zeros, so it hardly shows. But it is still there for
  disturbances (Q2.4).

**How to change the controller, and what you give up** (not tuned, as asked)

| to improve | change | what you give up |
|---|---|---|
| **rise time** | more gain k (higher f_c) | margins (MM is already at 6 dB), more overshoot, more noise amplification; the delay sets a hard floor of ~0.2 ms |
| **rise time without losing margins** | a reference pre-filter or feedforward (Q2.4) | nothing in stability; but it needs a good model, and actuator effort goes up |
| **overshoot** | lower k (higher PM/MM), or a reference pre-filter that rounds off the step | slower rise (lower bandwidth), or a delayed response |
| **settling time** | more MM (less ringing): lower gain, or a wider notch | bandwidth; less disturbance rejection |

---

### 2.4 Feedforward, and what it changes in the loop

**Can the ideal inverse F = 1/P be implemented? No.**
1. P has a **delay** e^(−sτ), so 1/P contains e^(+sτ): it would have to know r **220 µs in
   the future** (non-causal).
2. P has 8 poles and 5 zeros, so 1/P has **3 more zeros than poles**. That is a triple
   differentiator (improper): infinite gain at high frequency.
3. All zeros are in the left half-plane, so a *stable* inverse exists. But two zero pairs are
   very lightly damped (1532 Hz ζ 0.07, 2615 Hz ζ 0.01). Inverting them puts sharp resonances
   in F that would amplify any model error.

**Approximation used** (course recipe "inverse plant × low-pass",
[common/feedforwardF.m](common/feedforwardF.m)):

```
         1     s²/ω₀² + 2ζ₀s/ω₀ + 1
 F(s) = ---- · --------------------- · N2(s)        K0 = 0.575, ω₀ = 2π·490 Hz, ζ₀ = 0.1,
         K0       (s/ω_LP + 1)²                      f_LP = 3 kHz, N2 = the 2144 Hz notch of C
```

* **1/K0** gives the static voltage (the stiffness part). The **numerator** is the inverse of the
  490 Hz mass–spring mode (the mass and damping part).
* The **2nd-order low-pass** makes F proper and limits its high-frequency gain to
  (f_LP/f₀)²/K0 = 65.
* **N2** makes sure f does not excite the 2144 Hz mode. The feedback notch does not damp that mode,
  and f enters at the plant input. With N2 the ringing after a move drops from 27 mV to 9 mV (Q2.4 log).
* Not inverted: the delay, the 1000 Hz zero, the 1378/4000 Hz poles and the modes above 2 kHz.
  **Inverting more is not better here:** the full inverse 1/P0 tracks *worse* than this simple
  F (max error 2.58 V vs 2.46 V), because the uncompensated delay dominates the error.

Choice of the low-pass corner ([log](results/q24_log.txt), 2 ms move, Q2.2 feedback):

| feedforward | max\|e\| | rms e | max f | \|F\| at high frequency |
|---|---|---|---|---|
| none | 4.38 V | 1.37 V | – | – |
| f_LP = 1 kHz | 3.26 V | 1.16 V | 17.4 V | 7 |
| f_LP = 2 kHz | 2.73 V | 0.94 V | 17.4 V | 29 |
| **f_LP = 3 kHz (chosen)** | **2.46 V** | **0.84 V** | 17.5 V | 65 |
| f_LP = 5 kHz | 2.21 V | 0.76 V | 17.5 V | 181 |

A higher corner tracks better, but F gets more high-frequency gain: bigger f for fast
references and more sensitivity to model errors above 1 kHz. 3 kHz is the compromise.

**Transfer functions** (Figure 2; d is added at the plant input; n is added to the plant output,
**before** y, and y is what is fed back):

| from → to | (a) feedback only | (b) feedback + feedforward |
|---|---|---|
| r → y | T = PC/(1+PC) | **(PC + PF)/(1+PC) = T + PS·F** |
| r → e (tracking error) | S = 1/(1+PC) | **S·(1 − PF)** |
| d → y | P·S = P/(1+PC) | P·S (**same**) |
| n → y | S = 1/(1+PC) | S (**same**) |

Derivation for (b): u = C(r − y) + F r, y = P(u + d) + n, so y = PC r − PC y + PF r + Pd + n,
and y(1 + PC) = (PC + PF) r + P d + n. For (a), set F = 0.
Checked numerically with `connect`: the d→y and n→y paths of (b) equal PS and S to 10⁻¹³.

![ff freq](figures/q24_ff_freq.png)
![ff time](figures/q24_ff_time.png)

**What feedforward changes, and under which assumptions**
* **Tracking**: the error becomes S·(1 − PF) instead of S. Where F ≈ 1/P, the error is much
  smaller: **−24 dB vs −11 dB at 100 Hz, −65 dB vs −31 dB at 10 Hz**. In the 2 ms move the peak
  error halves (4.4 → 2.5 V).
  * Remaining error: the **delay**. |1 − e^(−jωτ)| ≈ ωτ is −17 dB at 100 Hz. In the time domain
    this is a velocity error of τ·ṙ = 2.1 V, which matches the 2.5 V that is left.
    *If* the reference is known in advance (it is generated by software), F can get it
    220 µs early ("preview"). Then the error drops to 1.0 V (−33 dB at 100 Hz).
  * Imperfect inversion **can make things worse**: around 500–1000 Hz the error with F is
    slightly larger than without (+4.8 vs +4.4 dB at 500 Hz), and the integrator "fights" the
    remaining delay error, which causes overshoot.
* **Disturbance rejection and noise**: **unchanged**. F is outside the loop, so it does not
  change 1 + PC, and the d→y and n→y paths are identical. Feedforward cannot reject unknown
  disturbances and cannot destabilise the loop.
* **Assumptions:** linear and time-invariant, the model P is right (gain, resonance frequency
  and damping), and no actuator saturation (u = Ce + f stays in range).
  With a model error ΔP, the error is S(1 − (P+ΔP)F) ≈ −S·ΔP·F, so the feedback has to
  correct it at the bandwidth of the loop.
* Note: the notch in C cancels the 490 Hz resonance in L, but the resonance **stays in the d → y
  path** (P·S peaks at +14 dB at 490 Hz in the figure). A force disturbance would make the stage ring.

---

### 2.5 Practical limits and your final design

**Requirements:** reference 0–10 V; feedforward |f| ≤ 30 V; |n → y| < 1.5 at all frequencies;
and the stability margins of Q2.2 must still hold.

**1. The noise requirement as a frequency-response condition**
From Figure 2, y is measured **after** n is added, so **n → y = S = 1/(1+PC)**. The requirement is

> **|S(jω)| < 1.5 for all ω ⇔ max|S| < 3.52 dB ⇔ the Nyquist curve stays outside a circle of radius 1/1.5 = 0.67 around −1.**

That is stricter than the modulus-margin requirement (radius 0.5).
*Other reading:* if y meant the *true* position (n added only to the measurement), then n → y = −T
and the condition is |T(jω)| < 1.5. The final design is checked against **both**.
F does not appear in either expression (Q2.4).

**2. Check of the Q2.2 design** ([log](results/q25_log.txt)): max|S| = 5.99 dB → |n→y| = 1.99 > 1.5, **FAIL**.
max|T| = 1.93 dB → 1.25 < 1.5, pass.
So the maximum-bandwidth design must be changed.

**3. Redesign:** same structure, new search with max|S| ≤ 3.4 dB and max|T| ≤ 3.4 dB
(a little below 3.52 dB), plus GM, PM and the single cross-over. The bandwidth still grows
slowly with the skewed-notch pole frequency f_p, but the **noise gain to the actuator**
(max|CS| above 1 kHz; u = −CS·n) grows much faster:

| f_p | best f_c | max\|CS\| above 1 kHz |
|---|---|---|
| 2000 Hz | 216 Hz | 9.2 dB |
| 2500 Hz | 230 Hz | 13.0 dB |
| **3000 Hz** | **238 Hz** | **17.5 dB** |
| 4000 Hz | 249 Hz | 22.9 dB |
| 5000 Hz | 255 Hz | 24.8 dB |

We **cap f_p at 3 kHz**: going to 5 kHz would buy 7 % more bandwidth for 7 dB more sensor noise
in u. That noise gain is then about the same as in the Q2.2 design (17.9 dB).

**Final controller**

```
 C_final(s) = 2600/s · N1(s) · N2(s)
 N1: skewed notch, zeros 490 Hz (ζ 0.1), poles 3000 Hz (ζ 0.3)
 N2: notch, zeros 2144 Hz (ζ 0.02), poles 2144 Hz (ζ 0.3)
 F(s): as in Q2.4 (f_LP = 3 kHz, with N2)
```

| check (final design) | value | requirement |
|---|---|---|
| bandwidth f_c | **238 Hz** | – |
| PM | 65.8° | ≥ 30° ✔ |
| GM | 11.6 dB | ≥ 6 dB ✔ |
| max\|S\| = max\|n→y\| | **3.40 dB = 1.48** | ≤ 6 dB ✔ and < 1.5 ✔ |
| max\|T\| | 0.0 dB = 1.00 | < 1.5 (other reading) ✔ |
| single cross-over, closed-loop stable | yes | ✔ |
| cross-check `allmargin` (Padé 10) | GM 11.6 dB, PM 65.8° | ✔ |

![noise](figures/q25_noise.png)

**4. Feedforward limit.** **Reference used:** hold 0 V for 1 ms, then a *minimum-jerk*
move from **0 to 10 V in 1 ms**, r(t) = 10·(10x³ − 15x⁴ + 6x⁵) with x = (t − 1 ms)/1 ms,
then hold 10 V. This uses the full 0–10 V range and starts and ends with zero velocity and acceleration.

> **Largest feedforward signal: max |f| = 18.1 V ≤ 30 V ✔**

![f check](figures/q25_feedforward.png)

* 17.4 V of it is simply the static part, 10 V/K0. The extra 0.7 V comes from accelerating the 490 Hz mode.
* The same F with faster moves: 0.75 ms → 19.0 V ✔, 0.5 ms → 24.1 V ✔, 0.4 ms → 32.9 V ✘,
  0.25 ms → 63.7 V ✘. A raw 10 V **step** would need **652 V**, because F has a gain of 65 at
  high frequency. So the f-limit is really a limit on **how aggressive the reference may be**
  (or on f_LP). That is why the reference must be shaped. No controller change is needed for
  this reference, and the feedback design does not affect f at all.

![final time](figures/q25_final_time.png)

Final design, the same 1 ms move: feedback only gives a max error of 8.1 V. Feedback +
feedforward gives 5.2 V, but y overshoots to 13.9 V because the integrator fights the delay
error. With 220 µs preview it is 2.3 V (max y 11.8 V). The error stays below 0.02 V
(0.2 % of 10 V) from 1.8 ms after the end of the move. Unit step (feedback only):
rise 684 µs, overshoot 1.5 %, settling 1.33 ms.

**5. The final trade-off**

| | Q2.2 design (max bandwidth) | **final design** |
|---|---|---|
| integrator gain k | 4080 | **2600** |
| skewed-notch poles | 2500 Hz | **3000 Hz** |
| bandwidth f_c | 376 Hz | **238 Hz** |
| PM / GM | 50.5° / 7.2 dB | **65.8° / 11.6 dB** |
| max\|S\| = max\|n→y\| | 5.99 dB (1.99) ✘ | **3.40 dB (1.48)** ✔ |
| max\|T\| | 1.93 dB | 0.00 dB |
| step: rise / overshoot / settling | 390 µs / 24 % / 2.6 ms | **684 µs / 1.5 % / 1.3 ms** |
| max f (1 ms move) | same F | **18.1 V** ✔ |
| margins with the resonance shifted ±5 % | max\|S\| up to 11.8 dB ✘ | max\|S\| 6.5 dB (−5 %), 4.0 dB (+5 %): close to the 6 dB limit |

* The **noise requirement costs 37 % bandwidth** (376 → 238 Hz). In return the loop
  amplifies sensor noise at most ×1.48, the step barely overshoots and settles 2× faster, and
  the design is much more robust to a shifted resonance.
* **Tracking speed is recovered with feedforward**, which does not change the noise or the
  stability. It is limited by the f ≤ 30 V budget (0→10 V moves faster than about 0.4–0.5 ms are
  not allowed) and by the 220 µs delay (use preview if the reference is known in advance).
* Remaining weak points (honest list):
  1. The bandwidth relies on cancelling a ζ = 0.1 resonance. With −5 % resonance shift the
     final design reaches max|S| = 6.5 dB, slightly over the 6 dB limit.
  2. The 490 Hz and 2144 Hz modes are cancelled, not damped, so force disturbances still excite them.
  3. Everything is checked on the model only. The measured stage of Part 1 has its resonance at
     ~716 Hz and its own delay, so this controller would need retuning for that stage.

---

## Summary of the final design

| | |
|---|---|
| feedback | C(s) = 2600/s · [skewed notch 490 Hz → 3 kHz] · [notch 2144 Hz] |
| feedforward | F(s) = (1/K0)(s²/ω₀² + 2ζ₀s/ω₀ + 1)/(s/ω_LP + 1)² · [notch 2144 Hz], f_LP = 3 kHz |
| bandwidth | 238 Hz (cross-over) |
| margins | PM 65.8°, GM 11.6 dB, max\|S\| 3.40 dB |
| noise | \|n → y\| ≤ 1.48 < 1.5 |
| feedforward | max \|f\| = 18.1 V for 0→10 V in 1 ms (limit 30 V) |
| step | rise 684 µs, overshoot 1.5 %, settling (2 %) 1.33 ms |

All of this can be reproduced with `main.m` in about one minute.
