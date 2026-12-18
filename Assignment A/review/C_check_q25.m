%% REVIEW of question 2.5 - practical limits and final design
% Lead: James.  Reviewer: Dirk.
%
% WHAT I CHECK
%   A. Noise: is the gain from n to y below 1.5 at every frequency?
%   B. Feedforward: is max|f| below 30 V, with the F of Q2.4?
%   C. Tracking: the peak errors with and without feedforward.
%
% HOW MY METHOD IS DIFFERENT
%   A. James calculates |S| = |1/(1+PC)| in the frequency domain. I add a real sine of 1 V
%      as sensor noise, simulate in time, and measure the amplitude of y.
%   B. James filters r with F. I write out F by hand: f needs r, its speed and its
%      acceleration, and I know these exactly because the reference is a formula.
%   C. I use my own step-by-step simulation (simLoop.m).
clear; close all; clc;

%% 1. Plant and controllers
X = load(findData('MSD2026_Plant_tf.mat'));  fn = fieldnames(X);  P = zpk(X.(fn{1}));
s = tf('s');
notch = @(fz,zz,fp,zp) zpk((s^2/(2*pi*fz)^2 + 2*zz*s/(2*pi*fz) + 1) / ...
                           (s^2/(2*pi*fp)^2 + 2*zp*s/(2*pi*fp) + 1));
N2   = notch(2144, 0.02, 2144, 0.3);
C22  = 4080/s * notch(490, 0.1, 2500, 0.3) * N2;      % Q2.2 design
Cfin = 2600/s * notch(490, 0.1, 3000, 0.3) * N2;      % final design

%% 2. A - noise test with sines
fList = [50 100 200 300 400 500 550 600 650 700 800 1000 1500 2000 3000 5000];
dt = 1e-6;  t = (0:dt:0.05)';  late = t > 0.03;       % use only the last 20 ms
amp = zeros(numel(fList), 2);
for i = 1:numel(fList)
    n = sin(2*pi*fList(i)*t);                         % noise of exactly 1 V
    X = [sin(2*pi*fList(i)*t(late)) cos(2*pi*fList(i)*t(late))];
    y = simLoop(C22,  P, 0*t, 0*t, n, dt);  amp(i,1) = norm(X \ y(late));
    y = simLoop(Cfin, P, 0*t, 0*t, n, dt);  amp(i,2) = norm(X \ y(late));
end
fprintf('A. Amplitude of y for 1 V of noise (limit 1.5 V)\n   f [Hz]    Q2.2    final\n');
fprintf('   %5d    %.2f    %.2f\n', [fList' amp]');
[m1, i1] = max(amp(:,1));  [m2, i2] = max(amp(:,2));
fprintf('   Largest: Q2.2 %.2f V at %d Hz, final %.2f V at %d Hz\n', m1, fList(i1), m2, fList(i2));
fprintf('   First version of the report: final design 3.3 dB (1.46) and "about 1.45".\n\n');

%% 3. B - feedforward signal, written out by hand
% F = (1/K0)*(s^2/w0^2 + 2*z0*s/w0 + 1) / (s/wLP + 1)^2.  In time:
%   g = (acceleration/w0^2 + 2*z0*speed/w0 + r) / K0,  then two low-pass filters.
dt = 0.5e-6;  t = (0:dt:10e-3)';
fprintf('B. Largest feedforward signal (limit 30 V, constant value %.1f V)\n', 10/0.575);
for Tm = [2 1 0.75 0.56 0.5]*1e-3
    fprintf('   0-10 V in %.2f ms: max|f| = %.1f V\n', Tm*1e3, max(abs(handF(t, Tm, 0))));
end
fprintf('   First version of the report: 18.1 V in 1 ms, with a different F than in Q2.4.\n\n');

%% 4. C - tracking of the 2 ms move with the final controller
tau = totaldelay(P);  [f, r] = handF(t, 2e-3, 0);
yA = simLoop(Cfin, P, r, 0*t, 0*t, dt);               % feedback only
yB = simLoop(Cfin, P, r, f,   0*t, dt);               % + feedforward
yC = simLoop(Cfin, P, r, handF(t, 2e-3, tau), 0*t, dt);   % + feedforward 220 us earlier
fprintf('C. 0-10 V in 2 ms         peak error    highest y\n');
fprintf('   Feedback only          %.1f V         %.1f V\n', max(abs(r-yA)), max(yA));
fprintf('   With feedforward       %.1f V         %.1f V\n', max(abs(r-yB)), max(yB));
fprintf('   With 220 us preview    %.1f V         %.1f V\n', max(abs(r-yC)), max(yC));

%% 5. Figure: my sine test on top of the calculated |S|
w = logspace(log10(20), 4, 2000)';  Sc = @(C) abs(1./(1 + squeeze(freqresp(P*C, 2*pi*w))));
figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 10]);
semilogx(w, Sc(C22), '--', 'Color', [.6 .6 .6], 'LineWidth', 1.2); hold on; grid on;
semilogx(w, Sc(Cfin), 'Color', [0 .45 .74], 'LineWidth', 1.4);
plot(fList, amp(:,1), 'o', 'Color', [.4 .4 .4]);
plot(fList, amp(:,2), 'o', 'Color', [.85 .1 .1], 'MarkerFaceColor', [.85 .1 .1]);
yline(1.5, 'r-', 'limit 1.5');  xlabel('frequency [Hz]'); ylabel('gain from n to y');
legend('|S| Q2.2', '|S| final', 'sine test Q2.2', 'sine test final', 'Location', 'northwest');
title('Noise requirement: sine test against calculation');
saveFigure('C_check_q25');

%% ---------- helper function ----------
function [f, r] = handF(t, Tm, early)
% Reference (minimum jerk, 0-10 V in Tm, starts at 1 ms) and the feedforward signal.
% early = how much earlier f is sent (preview) [s].
    K0 = 0.575;  w0 = 2*pi*490;  z0 = 0.1;  wLP = 2*pi*3000;  dt = t(2) - t(1);
    ref = @(x) 10*(10*x.^3 - 15*x.^4 + 6*x.^5);
    r = ref(min(max((t - 1e-3)/Tm, 0), 1));
    x = min(max((t + early - 1e-3)/Tm, 0), 1);            % x runs from 0 to 1 during the move
    speed = 10*(30*x.^2 - 60*x.^3 + 30*x.^4)/Tm;
    accel = 10*(60*x - 180*x.^2 + 120*x.^3)/Tm^2;
    g = (accel/w0^2 + 2*z0*speed/w0 + ref(x))/K0;
    a = exp(-wLP*dt);  f1 = 0*t;  f = 0*t;                % two low-pass filters in a row
    for k = 2:numel(t)
        f1(k) = a*f1(k-1) + (1-a)*(g(k)+g(k-1))/2;
        f(k)  = a*f(k-1)  + (1-a)*(f1(k)+f1(k-1))/2;
    end
end
