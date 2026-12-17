%% REVIEW of question 2.3 - step response
% Lead: James.  Reviewer: Dirk.
%
% WHAT I CHECK
%   A. Is the 220 us delay really in the simulation?
%   B. Rise time, overshoot, settling time and final value.
%   C. The frequencies used in the explanation: -3 dB point and peaks of |T| and |S|.
%   D. "The shoulder and slow tail are caused by imperfect cancellation of the resonances."
%
% HOW MY METHOD IS DIFFERENT
%   James uses feedback(C*P,1) and stepinfo. I simulate the loop step by step myself
%   (simLoop.m) and read the numbers from the curve with my own code.
%   For C, I get |T| from the FFT of my own step response instead of from a Bode plot.
clear; close all; clc;

%% 1. Plant and the controller of Q2.2
X = load(findData('MSD2026_Plant_tf.mat'));  fn = fieldnames(X);  P = zpk(X.(fn{1}));
s = tf('s');
notch = @(fz,zz,fp,zp) zpk((s^2/(2*pi*fz)^2 + 2*zz*s/(2*pi*fz) + 1) / ...
                           (s^2/(2*pi*fp)^2 + 2*zp*s/(2*pi*fp) + 1));
C = 4080/s * notch(490, 0.1, 2500, 0.3) * notch(2144, 0.02, 2144, 0.3);

%% 2. Simulate the unit step, with and without the delay
dt = 0.5e-6;  t = (0:dt:20e-3)';  one = ones(size(t));  zero = 0*t;
y  = simLoop(C, P, one, zero, zero, dt);
P0 = P;  P0.InputDelay = 0;
y0 = simLoop(C, P0, one, zero, zero, dt);

%% 3. A - the delay
% Right after the dead time the output is still tiny, so I use a small limit.
fprintf('A. First movement (y > 0.0001):  with delay %.0f us,  without delay %.0f us\n', ...
        1e6*t(find(abs(y) > 1e-4, 1)), 1e6*t(find(abs(y0) > 1e-4, 1)));
fprintf('   The plant has a delay of %.0f us.\n\n', totaldelay(P)*1e6);

%% 4. B - step-response values, read from the curve
rise = @(y) t(find(y >= 0.9, 1)) - t(find(y >= 0.1, 1));
settle = @(y, band) t(find(abs(y - 1) > band, 1, 'last'));
fprintf('B.                      own value    report\n');
fprintf('   Rise time 10-90%%     %.2f ms      0.39 ms\n', rise(y)*1e3);
fprintf('   Overshoot            %.1f %%       24.4 %%\n', 100*(max(y)-1));
fprintf('   Settling time 2%%     %.2f ms      2.60 ms\n', settle(y, 0.02)*1e3);
fprintf('   Final value          %.3f        1.000\n', y(end));
fprintf('   Settling time with a band of 1.8 / 2.0 / 2.2 %%: %.2f / %.2f / %.2f ms\n', ...
        1e3*[settle(y, 0.018) settle(y, 0.02) settle(y, 0.022)]);
fprintf('   Without delay: rise time %.2f ms, overshoot %.1f %%\n\n', rise(y0)*1e3, 100*(max(y0)-1));

%% 5. C - frequencies from the step response itself
% The slope of a step response is the impulse response. Its FFT is T. And S = 1 - T.
n = 2^20;  T = fft([diff(y); 0], n);  f = (0:n-1)'/(n*dt);
S = 1 - T;  b = find(f > 50 & f < 3000);
f3 = f(b(find(abs(T(b)) < 1/sqrt(2), 1)));
[mT, i] = max(abs(T(b)));  fT = f(b(i));
[mS, i] = max(abs(S(b)));  fS = f(b(i));
fprintf('C.                      own value            report\n');
fprintf('   |T| at -3 dB         %.0f Hz               889 Hz\n', f3);
fprintf('   Peak of |T|          %.2f at %.0f Hz       1.25 at 577 Hz\n', mT, fT);
fprintf('   Peak of |S|          %.2f at %.0f Hz       1.99 at 698 Hz\n', mS, fS);
fprintf('   0.35 / f(-3 dB)      %.2f ms              0.39 ms\n\n', 0.35/f3*1e3);

%% 6. D - is the cancellation really imperfect?
[wp, zp] = damp(P0);  [wz, zz] = damp(1/(C*s));           % poles of P, zeros of C
fprintf('D. Zeros of C and the closest pole of P (frequency, damping)\n');
for i = find([true; diff(wz) > 1])'
    if min(abs(wp - wz(i)))/wz(i) < 0.05
        [~, j] = min(abs(wp - wz(i)));
        fprintf('   C: %.1f Hz, %.3f    P: %.1f Hz, %.3f\n', wz(i)/2/pi, zz(i), wp(j)/2/pi, zp(j));
    end
end
fprintf('   If these are equal, the cancellation is exact in this simulation.\n');

%% 7. Figure
figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 9]);
plot(t*1e3, y, 'LineWidth', 1.5); hold on; grid on;  plot(t*1e3, y0, '--', 'LineWidth', 1.2);
yline([0.98 1.02], 'k:');  xline(0.22, 'r:', '220 \mus');
xlim([0 5]); xlabel('time [ms]'); ylabel('y [V]');
legend('own simulation', 'own simulation without delay', 'Location', 'southeast');
title('Step response, simulated step by step');
saveFigure('C_check_q23');
