function [C2, A] = c2_design(M)
%C2_DESIGN  C2 = C1 * A, with A an anti-notch (resonant gain) at the 20 Hz disturbance.
%   A(s) = (s^2 + 2*zz*w*s + w^2) / (s^2 + 2*zp*w*s + w^2)
%   |A(j w)| = zz/zp = 8, so the loop gain at 20 Hz goes up 8x and, because
%   |L| >> 1 there, |PS| = |P|/|1+L| goes down by almost exactly 8x.
%   zz = 0.3 keeps the extra phase lag at the 238 Hz crossover small
%   (larger zz broke the |S| < 1.5 noise limit, see question 1.3).
    s  = tf('s');
    fd = 20;  w = 2*pi*fd;  zz = 0.3;  ratio = 8;  zp = zz/ratio;
    A  = zpk((s^2 + 2*zz*w*s + w^2) / (s^2 + 2*zp*w*s + w^2));
    C2 = M.C1 * A;
end
