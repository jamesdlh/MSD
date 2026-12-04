# claude-assignment: full worked solution of MSD Assignment 1, Part A, bruh

This folder is a complete, reproducible worked solution of
**ME46085 Mechatronic System Design, Assignment 1 Part A (2026–2027)**,
made in MATLAB R2026b.

> **Read this first: AI-generated reference.**
> Claude (an AI) generated everything in this folder. The brief says you
> *may use AI to help with code, but you must check every result yourself*,
> and the individual reflection (criteria A–D) must describe **your own**
> work, with your own checks, and how you used AI.
> Use this folder as a reference to check against and to learn from, not as
> something to hand in unchanged.

**The answers are in [`REPORT.md`](REPORT.md).** It goes question by
question: what is asked, what we did step by step, the result, and how far
to trust it.

## How to run it

1. Open MATLAB (it needs the **Signal Processing Toolbox** and the
   **Control System Toolbox**).
2. Run `main.m`. It runs every question in order and takes a few minutes.
3. Every script
   * saves its plots in `figures/` (PNG), and
   * writes every number it prints into `results/qXX_log.txt`.

You can also run a single question, for example `run('part2/q22_feedback.m')`.
Each script needs the results of the questions before it, which are saved
in `results/*.mat`. So run the scripts in order the first time.

## What is where

| Folder / file | Contents |
|---|---|
| `data/` | The three files given with the assignment (unchanged copies) |
| `common/` | Small helper functions used by every script (loading, FRF estimation, margins, filters) |
| `part1/q12_signals.m` | Q1.2 – what the measured signals tell you, 5× amplitude |
| `part1/q13_frf.m` | Q1.3 – frequency responses S, CS, T with two window settings |
| `part1/q14_plant_controller.m` | Q1.4 – plant and controller from the closed-loop data, with checks |
| `part1/q15_physics.m` | Q1.5 – physical model, what is and is not identifiable, what-ifs |
| `part1/q16_controller.m` | Q1.6 – which elements are inside the controller |
| `part2/q21_plant.m` | Q2.1 – the design plant: poles, zeros, phase budget |
| `part2/q22_feedback.m` | Q2.2 – feedback design for maximum bandwidth, Nyquist sketch |
| `part2/q23_step.m` | Q2.3 – step response with the exact delay |
| `part2/q24_feedforward.m` | Q2.4 – feedforward and the transfer functions |
| `part2/q25_limits.m` | Q2.5 – noise and feedforward limits, final design |
| `main.m` | Runs everything |
| `figures/` | All plots (generated) |
| `results/` | All numbers (`qXX_log.txt`) and intermediate `.mat` files (generated) |
| `REPORT.md` | The written answers |

Q1.1 is a written answer only, so it has no script. Its evidence comes from Q1.2–Q1.4.

## Conventions used everywhere

* All signals are in volts. Ts = 30 µs, so fs = 33.3 kHz.
* Magnitudes are in dB (20·log10|H|) and phases in degrees.
* **Bandwidth** = the open-loop cross-over frequency f_c, where |L| = 1 (as in the lectures).
* **Modulus margin**: the shortest distance from L(jω) to −1, which equals 1/max|S|.
  "MM ≤ 6 dB" means max|S| ≤ 6 dB, i.e. a distance of at least 0.5.
* The 220 µs delay of the design plant is kept **exact** in every frequency
  response and step response. MATLAB keeps it as an internal delay. A Padé
  approximation is used only as a cross-check.
