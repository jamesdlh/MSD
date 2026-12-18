%% Question 2.1 - Why the delay cannot be inverted, and feedforward with time advancing
% Assignment A feedforward:  f(t) = F r(t),          F ~ P0^-1 (DC gain, 490 Hz mode, 2x LP at 3 kHz)
% Time-advanced feedforward: f(t) = F r(t + tau_a),  tau_a = tau = 220 us
%   i.e. FF = F * e^{+s tau_a}; realisable only because r is known tau_a in advance.
% Reference: minimum-jerk move 0 -> 10 um, move time Tm. Limit: max|f| <= 30 V.
clearvars; close all;
here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..', 'common'));
M = setup_msd2();  log = fopen(fullfile(here, 'q21_log.txt'), 'w');  pr = @(varargin) fprintf2(log, varargin{:});
tau = M.tau;  h = 10;  t0 = 1e-3;  dt = 1e-6;  t = (0:dt:8e-3)';

%% 1. What F does with the delay: P*F in the frequency domain
f  = logspace(1, 4, 2000)';
PF = squeeze(freqresp(M.P*M.F, 2*pi*f));  P0F = squeeze(freqresp(M.P0*M.F, 2*pi*f));
pr('Phase of P*F (Assignment A FF) and of P0*F (= with time advance):\n');
for fq = [50 100 200 500 1000]
    [~, i] = min(abs(f - fq));
    pr('  %5g Hz: |PF| %.3f, phase %7.1f deg | phase(P0 F) %6.1f deg | delay alone -w tau = %6.1f deg\n', ...
       fq, abs(PF(i)), rad2deg(angle(PF(i))), rad2deg(angle(P0F(i))), -360*fq*tau);
end
% effective lag of the low-pass part of F (group delay at low frequency)
pr('Group delay of the two 3 kHz low-pass filters at DC: 2/(2*pi*3000) = %.1f us\n\n', 2/(2*pi*M.fLP)*1e6);

%% 2. The 30 V limit: how fast may the move be?
pkf = @(Tm) max(abs(lsim(M.F, mjref(t, h, Tm, t0), t)));
pr('Peak feedforward voltage for a %g um minimum-jerk move:\n', h);
for Tm = [0.4 0.5 0.6 0.75 1 2]*1e-3, pr('  Tm = %.2f ms: max|f| = %.2f V\n', Tm*1e3, pkf(Tm)); end
Tlim = fzero(@(x) pkf(x) - 30, [0.3e-3 1e-3]);
pr('  30 V is reached at Tm = %.3f ms. Chosen: Tm = 1 ms (margin of a factor %.1f).\n', Tlim*1e3, 30/pkf(1e-3));
pr('  Constant part 10 um / K0 = %.2f V; a raw 10 um step would ask %.0f V (not allowed).\n\n', h/M.K0, h*(M.fLP/490)^2/M.K0);
Tm = 1e-3;

%% 3. Simulate: feedback + FF without and with time advance
r    = mjref(t, h, Tm, t0);
rAdv = mjref(t + tau, h, Tm, t0);                         % the reference tau ahead
fB   = lsim(M.F, r, t);   fC = lsim(M.F, rAdv, t);
Tcl  = feedback(M.C1*M.P, 1);  PS = feedback(M.P, M.C1);  % exact delay: tau = 220 dt
yB = lsim(Tcl, r, t) + lsim(PS, fB, t);
yC = lsim(Tcl, r, t) + lsim(PS, fC, t);
yFFonlyB = lsim(M.P*M.F, r, t);  yFFonlyC = lsim(M.P*M.F, rAdv, t);
pr('Tracking error, Tm = 1 ms, feedback C1 in both cases:\n');
pr('  FB + FF, no advance:   max|e| %.3f um, RMS %.4f um\n', max(abs(r - yB)), rms(r - yB));
pr('  FB + FF, 220 us adv.:  max|e| %.3f um, RMS %.4f um\n', max(abs(r - yC)), rms(r - yC));
pr('  FF alone (no feedback): max|e| %.3f um (no adv.) vs %.3f um (adv.)\n', max(abs(r - yFFonlyB)), max(abs(r - yFFonlyC)));
pr('  Estimate without advance: tau * max(dr/dt) = %.3f um\n', tau*1.875*h/Tm);
pr('  max|f| %.2f V (no adv.), %.2f V (adv.) - advancing only shifts f in time\n', max(abs(fB)), max(abs(fC)));

fig = newfig(17, 15);
subplot(3,1,1);
plot(t*1e3, r, 'k', t*1e3, rAdv, 'k--', 'LineWidth', 1.2); grid on; xlim([0.5 3]);
ylabel('[\mum]'); legend('r(t)', 'r(t + 220 \mus), used by the FF', 'Location', 'southeast');
title('Time advance: the feedforward is fed the reference 220 \mus early');
subplot(3,1,2);
plot(t*1e3, fB, 'Color', [.6 .6 .6], 'LineWidth', 1.3); hold on;
plot(t*1e3, fC, 'Color', [0 .45 .74], 'LineWidth', 1.3); yline(30, 'r--', '30 V'); yline(-30, 'r--');
grid on; xlim([0.5 3]); ylim([-35 35]); ylabel('f [V]');
legend('F r(t)', 'F r(t + \tau)', 'Location', 'southeast'); title(sprintf('Feedforward signal: peak %.1f V', max(abs(fC))));
subplot(3,1,3);
plot(t*1e3, r - yB, 'Color', [.6 .6 .6], 'LineWidth', 1.3); hold on;
plot(t*1e3, r - yC, 'Color', [0 .45 .74], 'LineWidth', 1.3); grid on; xlim([0.5 4]);
xlabel('time [ms]'); ylabel('e = r - y [\mum]'); legend('no advance', '220 \mus advance', 'Location', 'northeast');
title('Tracking error with feedback C_1 + feedforward');
savefig2(fig, fullfile(here, 'q21_timeadvance.png'));
fclose(log);

function fprintf2(fid, varargin)
    fprintf(varargin{:});  fprintf(fid, varargin{:});
end
