%% Q2.4  Feedforward, and what it changes in the loop
% -------------------------------------------------------------------------
% TRANSFER FUNCTIONS (Figure 2; y is the MEASURED output, n is added before y)
%   (a) feedback only:  u = C (r - y),             y = P (u + d) + n
%         y = T r + P S d + S n          S = 1/(1+PC),  T = PC/(1+PC)
%         e = r - y = S r - P S d - S n
%   (b) with feedforward: u = C (r - y) + F r,      y = P (u + d) + n
%         y = (PC + PF)/(1+PC) r + P S d + S n = [T + P S F] r + P S d + S n
%         e = r - y = S (1 - P F) r - P S d - S n
%   -> F only appears in the r-path. d- and n-paths are identical in (a) and (b).
%   -> Perfect tracking (e = 0 for every r) needs F = 1/P.
%
% WHAT THIS SCRIPT DOES (step by step)
%   Step 1  Load plant and the Q2.2 controller.
%   Step 2  Explain why F = 1/P cannot be built (delay + relative degree).
%   Step 3  Build the practical F (common/feedforwardF.m); choose its low-pass
%           corner from a small comparison (and compare with the full inverse).
%           F also gets the 2144 Hz notch so it does not excite that mode.
%   Step 4  Check numerically that d->y and n->y do not change, and how much
%           r->e improves: |S| versus |S (1 - P F)|.  Also: with 220 us PREVIEW.
%   Step 5  Time simulation with a smooth 0 -> 10 V reference (2 ms move),
%           with and without F, and with F getting r 220 us early (preview).
% OUTPUT
%   figures/q24_ff_freq.png, figures/q24_ff_time.png, results/q24_log.txt
% -------------------------------------------------------------------------
clearvars; close all;
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))), 'common'));
P = msdPaths();
logFile = fullfile(P.results, 'q24_log.txt'); if exist(logFile,'file'), delete(logFile); end
diary(logFile); diary on;
fprintf('==== Q2.4  Feedforward ====\n');

%% Step 1 - load
G = loadPlant();  tau = totaldelay(G);  s = tf('s');
D = load(fullfile(P.results, 'C_22.mat'));  C = D.C22;

%% Step 2 - the ideal inverse
G0 = G;  G0.InputDelay = 0;
fprintf('Ideal F = 1/P = exp(+s*%.0fus) * (1/P0):\n', tau*1e6);
fprintf('   exp(+s tau) = a PREDICTION of %.0f us into the future -> not causal\n', tau*1e6);
fprintf('   P0 has %d poles and %d zeros -> 1/P0 has %d more zeros than poles -> improper (pure derivatives)\n', ...
        numel(pole(G0)), numel(zero(G0)), numel(pole(G0)) - numel(zero(G0)));
fprintf('   all zeros of P0 are in the left half plane (stable inverse possible): %d\n', all(real(zero(G0)) < 0));
fprintf('   but two zero pairs are very lightly damped (1532 Hz zeta 0.07, 2615 Hz zeta 0.01):\n');
fprintf('   inverting them gives sharp resonances in F -> very sensitive to model errors.\n');

%% Step 3 - practical feedforward: choose the low-pass corner
% Trade-off: a higher corner = less lag (better tracking) but a higher
% high-frequency gain of F ((fLP/f0)^2/K0): bigger f for fast references and
% more sensitivity to model errors above 1 kHz. Compare a few corners, and the
% full rational inverse 1/P0 (all zeros/poles inverted, 3rd-order low-pass).
dt = 0.5e-6;
[t, r] = minJerkRef(2e-3, 10, 1e-3, 8e-3, dt);             % test reference: 0 -> 10 V in 2 ms
Ta = feedback(C*G, 1);  PS = feedback(G, C);  ya = lsim(Ta, r, t);
fprintf('\nChoice of the low-pass corner (2 ms move, feedback = Q2.2 design):\n');
fprintf('%-30s %10s %10s %12s %12s\n', 'feedforward', 'max|e| [V]', 'rms e [V]', 'max f [V]', '|F(inf)|');
fprintf('%-30s %10.3f %10.3f %12s %12s\n', 'none (feedback only)', max(abs(r - ya)), rms(r - ya), '-', '-');
for fl = [1000 2000 3000 5000]
    Fx = feedforwardF(G, fl);  fx = lsim(Fx, r, t);  yx = ya + lsim(PS, fx, t);
    fprintf('%-30s %10.3f %10.3f %12.2f %12.1f\n', sprintf('DC + 490 Hz inverse, fLP %d', fl), ...
            max(abs(r - yx)), rms(r - yx), max(abs(fx)), (fl/490)^2/dcgain(G0));
end
Ffull = zpk(minreal(1/G0) / (s/(2*pi*3000) + 1)^3);
fx = lsim(Ffull, r, t);  yx = ya + lsim(PS, fx, t);
fprintf('%-30s %10.3f %10.3f %12.2f %12s\n', 'full inverse 1/P0, fLP 3000', max(abs(r - yx)), rms(r - yx), max(abs(fx)), 'resonant');
fLP = 3000;                                   % chosen low-pass corner [Hz]
F   = feedforwardF(G, fLP);
fF0 = lsim(F, r, t);  yF0 = ya + lsim(PS, fF0, t);
fprintf('\nPractical F(s) = (1/K0)(s^2/w0^2 + 2 z0 s/w0 + 1)/(s/wLP + 1)^2 * N2(s), K0 = %.4f, f0 = 490 Hz, z0 = 0.1, fLP = %d Hz\n', ...
        dcgain(G0), fLP);
fprintf('   N2 = the same 2144 Hz notch as in C, so f does not excite the lightly damped 2144 Hz mode\n');
Fno = feedforwardF(G, fLP, false);  fno = lsim(Fno, r, t);  yno = ya + lsim(PS, fno, t);
late = t > 6e-3;                              % move ends at 3 ms; the normal settling is over by ~6 ms
fprintf('   ringing late after the move (t > 6 ms): peak-to-peak e = %.3f V without N2 in F, ', max(r(late)-yno(late)) - min(r(late)-yno(late)));
fprintf('%.3f V with N2\n', max(r(late)-yF0(late)) - min(r(late)-yF0(late)));
fprintf('   |F| at DC = %.3f (= 1/K0), |F| at high frequency -> (fLP/f0)^2/K0 = %.1f\n', dcgain(F), (fLP/490)^2/dcgain(G0));

%% Step 4 - frequency-domain check
f  = logspace(0, log10(2e4), 6000);  w = 2*pi*f;
Pf = squeeze(freqresp(G, w));  Cf = squeeze(freqresp(C, w));  Ff = squeeze(freqresp(F, w));
S  = 1./(1 + Pf.*Cf);
Ea = S;                                      % r -> e, feedback only
Eb = S .* (1 - Pf.*Ff);                      % r -> e, with feedforward
Ep = S .* (1 - Pf.*Ff.*exp(1j*w(:)*tau));    % with feedforward that gets r 220 us EARLY (preview)
Dy = Pf .* S;                                % d -> y (both structures)
Ny = S;                                      % n -> y (both structures)
% numeric proof that d->y and n->y are identical in (a) and (b): build (b) with connect()
C.u = 'e';  C.y = 'uc';  F.u = 'r';  F.y = 'f';  G.u = 'up';  G.y = 'yp';
sumE = sumblk('e = r - y');  sumU = sumblk('up = uc + f + d');  sumY = sumblk('y = yp + n');
CLb  = connect(C, F, G, sumE, sumU, sumY, {'r', 'd', 'n'}, 'y');
Hb   = freqresp(CLb, w);                     % 1 x 3 x Nw
fprintf('\nmax | (d->y)_b - P S |  = %.2e\n', max(abs(squeeze(Hb(1,2,:)) - Dy)));
fprintf('max | (n->y)_b - S |    = %.2e\n', max(abs(squeeze(Hb(1,3,:)) - Ny)));
fprintf('max | (r->y)_b - (T + P S F) | = %.2e\n', max(abs(squeeze(Hb(1,1,:)) - (1 - S + Pf.*S.*Ff))));
fprintf('\nTracking error |r -> e| (dB):\n%8s %12s %12s %16s %14s\n', 'f [Hz]', 'FB only', 'FB + FF', 'FB + FF + preview', '|1-PF|');
for fq = [1 10 50 100 200 300 500 1000]
    [~, i] = min(abs(f - fq));
    fprintf('%8.0f %12.1f %12.1f %16.1f %14.1f\n', fq, 20*log10(abs(Ea(i))), 20*log10(abs(Eb(i))), ...
            20*log10(abs(Ep(i))), 20*log10(abs(1 - Pf(i)*Ff(i))));
end
fprintf('Delay alone limits the FF: |1 - exp(-j w tau)| = %.1f dB at 100 Hz, %.1f dB at 10 Hz\n', ...
        20*log10(abs(1 - exp(-1j*2*pi*100*tau))), 20*log10(abs(1 - exp(-1j*2*pi*10*tau))));

fig = newFig(17, 10);
semilogx(f, 20*log10(abs(Ea)), 'k', 'LineWidth', 1.4); hold on;
semilogx(f, 20*log10(abs(Eb)), 'Color', [0 0.45 0.74], 'LineWidth', 1.3);
semilogx(f, 20*log10(abs(Ep)), '--', 'Color', [0.47 0.67 0.19], 'LineWidth', 1.3);
semilogx(f, 20*log10(abs(Dy)), ':', 'Color', [0.85 0.33 0.10], 'LineWidth', 1.3);
xlim([1 2e4]); ylim([-90 15]); xlabel('frequency [Hz]'); ylabel('magnitude [dB]');
legend('r \rightarrow e, feedback only (= S = n \rightarrow y)', 'r \rightarrow e, with feedforward', ...
       'r \rightarrow e, feedforward with 220 \mus preview', 'd \rightarrow y = PS (same with and without F)', ...
       'Location', 'southeast', 'FontSize', 9);
title('What the feedforward changes: only the reference path');
saveFig(fig, 'q24_ff_freq');

%% Step 5 - time simulation with a smooth 0 -> 10 V reference
C.u = ''; C.y = ''; F.u = ''; F.y = ''; G.u = ''; G.y = '';       % clear signal names again
fsig = lsim(F, r, t);                         % feedforward signal f = F r
yb  = ya + lsim(PS, fsig, t);                 % superposition: y = T r + P S f
rAdv = interp1(t, r, t + tau, 'linear', r(end));    % r known 220 us in advance (preview)
fAdv = lsim(F, rAdv, t);
yp  = ya + lsim(PS, fAdv, t);
fprintf('\nTime simulation with the chosen F (fLP = %d Hz), 0 -> 10 V minimum-jerk move in 2 ms:\n', fLP);
fprintf('   feedback only        : max |e| = %.3f V, rms e = %.3f V\n', max(abs(r - ya)), rms(r - ya));
fprintf('   feedback + FF        : max |e| = %.3f V, rms e = %.3f V\n', max(abs(r - yb)), rms(r - yb));
fprintf('   FB + FF with preview : max |e| = %.3f V, rms e = %.3f V\n', max(abs(r - yp)), rms(r - yp));
fprintf('   velocity error estimate tau * max(dr/dt) = %.2f V (what the delay alone causes)\n', tau*1.875*10/2e-3);
fprintf('   type-1 loop velocity error max(dr/dt)/(k*K0) = %.2f V (feedback only)\n', 1.875*10/2e-3/(D.kF*dcgain(G0)));
fprintf('   max f (feedforward signal) = %.2f V\n', max(abs(fsig)));
cA = [0.55 0.55 0.55];  cB = [0 0.45 0.74];  cP = [0.47 0.67 0.19];
fig = newFig(17, 13);
subplot(2,1,1);
plot(t*1e3, r, 'k:', 'LineWidth', 1.2); hold on;
plot(t*1e3, ya, 'Color', cA, 'LineWidth', 1.2);
plot(t*1e3, yb, 'Color', cB, 'LineWidth', 1.3);
plot(t*1e3, yp, '--', 'Color', cP, 'LineWidth', 1.3);
ylabel('[V]'); legend('r', 'y, feedback only', 'y, + feedforward', 'y, + FF with 220 \mus preview', 'Location', 'southeast');
title('0 \rightarrow 10 V in 2 ms (minimum-jerk reference)');
subplot(2,1,2);
plot(t*1e3, r - ya, 'Color', cA, 'LineWidth', 1.2); hold on;
plot(t*1e3, r - yb, 'Color', cB, 'LineWidth', 1.3);
plot(t*1e3, r - yp, '--', 'Color', cP, 'LineWidth', 1.3);
xlabel('time [ms]'); ylabel('error e = r - y [V]');
saveFig(fig, 'q24_ff_time');
save(fullfile(P.results, 'F_24.mat'), 'F', 'fLP');
diary off;
