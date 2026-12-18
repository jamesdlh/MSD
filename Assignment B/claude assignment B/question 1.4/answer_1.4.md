# 1.4 What happens when inputs are not sinusoids?

**Code (supporting numbers only, the question asks for the method):** `q14_triangle.m`. **Numbers:** `q14_log.txt`. **Figure:** `q14_triangle.png`.

## Method

1. **Split the triangle into sines (Fourier series).** A triangle wave with peak A and fundamental f₀ = 20 Hz holds only **odd harmonics**:
   d(t) = (8A/π²) · Σ over k = 1, 3, 5, … of (−1)^((k−1)/2) · sin(2π·k·f₀·t) / k².
   So the components are at 20, 60, 100, 140 Hz and so on, with amplitudes 8A/(π²k²): 81 % of A at 20 Hz, then 9 %, 3.2 %, 1.7 %, … of A. We take A = 10.0 V, the amplitude of the 20 Hz component of d.
2. **Pass every harmonic through the loop.** The system is linear, so each harmonic gives a sine in x (and y) with amplitude |a_k|·|PS(j·2π·k·f₀)| and a phase shift of ∠PS. The harmonics that matter are those where the product is still significant. The input amplitudes fall as 1/k², but below the crossover **|PS| rises with frequency** (|PS| ≈ |P|/|L| with an integrator in C). So the output harmonics only fall as about 1/k, and harmonics up to the crossover (about 240 Hz, k ≤ 11) all count.
3. **Combine them.**
   - **RMS:** the harmonics are at different frequencies, so they are orthogonal over a period, and their **powers add**: RMS² = Σ (|a_k||PS_k|)²/2. This is the same as putting the line spectrum of the triangle into the PSD of 1.2.
   - **Peak:** powers don't give the peak. For that the harmonics must be added **with their phases** (∠PS_k): a Fourier sum, or simply a time simulation of the loop with a triangular input. Σ|a_k||PS_k| is a safe upper bound.
4. **What we need to know, and assume.**
   - |PS| and ∠PS at all odd harmonics, which needs a reliable plant model up to a few hundred Hz, including the delay.
   - The waveform: the exact peak, a frequency exactly at 20 Hz, and a perfect triangle with sharp corners. Rounded corners would weaken the high harmonics.
   - The loop is linear (no saturation).
   - Steady state.
   - For the measured y, how the triangle relates to n. In 1.2 the 20 Hz lines of d and n were correlated.

## Do we expect C2 to still reduce the effect of d by 5×?

**No.** C2's anti-notch raises the gain only in a narrow band around 20 Hz. The fundamental is still reduced 8×. The 3rd harmonic at 60 Hz is already outside that band, and there C2 is even about 2–4 % *worse* than C1 (the waterbed effect from 1.3). For the sine of 1.3 everything was at 20 Hz. For the triangle, part of the error now sits at 60, 100, 140 Hz and higher, and C2 doesn't touch those.

The numbers back this up (`q14_log.txt`, `q14_triangle.png`):

| Stage position x | C1 | C2 | Reduction |
|---|---|---|---|
| amplitude at 20 Hz | 0.392 µm | 0.049 µm | 8.0× |
| amplitude at 60 Hz | 0.132 µm | 0.135 µm | 0.98× |
| **RMS (powers added)** | 0.316 µm | 0.159 µm | **2.0×** |
| **peak (with phases)** | 0.614 µm | 0.626 µm | **0.98×, no reduction** |

The time simulation with a real triangle (exact delay, steady state) gives exactly the same RMS and peak values. That confirms the superposition method.

**Why.** The fundamental carries 98.6 % of the *input* power, so the triangle looks like a sine. Because |PS| rises with frequency, the harmonics carry **95 % of the output error power for C2**. The peak of x comes from the sharp corners of the triangle, which are made of the high harmonics, so it doesn't improve at all. A single-frequency design is only valid when the input really is one sine, or when the loop is good at every frequency where the input has energy. Here a broad gain increase, such as more bandwidth or an extra integrator, would be needed. That conflicts with the noise limit found in 1.3. A better option is to shape the *reference* or the source of d to round off the corners.

**Limits of this reasoning.** It assumes a perfect triangle at exactly 20 Hz, and a linear loop with no saturation. For y (not x) it also leaves out the correlation with n, which 1.2 showed matters for the measured error.
