function F = feedforwardF(G, fLP, useNotch)
%FEEDFORWARDF  Practical inverse-plant feedforward (course recipe: inverse plant x low-pass).
%   The ideal F = 1/P is impossible (P has a delay -> 1/P needs the future,
%   and P has 3 more poles than zeros -> 1/P is improper). We therefore invert
%   only the part that matters at low/mid frequency:
%       P_lf(s) = K0 * w0^2 / (s^2 + 2*z0*w0*s + w0^2)   (DC gain + 490 Hz mode)
%   and add a 2nd-order low-pass (corner fLP) to make F proper:
%       F(s) = (1/K0) * (s^2/w0^2 + 2*z0*s/w0 + 1) / (s/wLP + 1)^2   [* N2(s)]
%   useNotch = true (default) also multiplies by the same 2144 Hz notch N2
%   that the feedback controller uses. Reason: the feedback notch does NOT
%   damp the 2144 Hz mode, it only stops the controller from exciting it.
%   f enters at the plant input, so without N2 the feedforward would make
%   that lightly damped mode (zeta 0.02) ring.
%   The delay, the 1000 Hz zero, the 1378/4000 Hz poles and the modes above
%   2 kHz are NOT inverted.
if nargin < 3, useNotch = true; end
s   = tf('s');
G0  = G;  G0.InputDelay = 0;
K0  = dcgain(G0);
w0  = 2*pi*490;  z0 = 0.1;  wLP = 2*pi*fLP;
F   = zpk((1/K0) * (s^2/w0^2 + 2*z0*s/w0 + 1) / (s/wLP + 1)^2);
if useNotch, F = F * notchFilter(2144, 0.02, 2144, 0.3); end
end
