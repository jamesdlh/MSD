%% Question 2.3 - What if the delay estimate is wrong? (advance 0.18 ms on a 0.22 ms plant)
% With advance tau_a on a plant with delay tau, the reference -> error function is
%   e/r = S (1 - P0 F e^{-j w (tau - tau_a)})
% so a mismatch dtau = tau - tau_a leaves a residual delay. For P0 F ~ 1 (low frequency):
%   |1 - e^{-j w dtau}| = 2 sin(w dtau / 2) ~ w dtau   -> error grows with frequency,
%   and in time: e ~ dtau * dr/dt (scaled down by S where the feedback is active).
clearvars; close all;
here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..', 'common'));
M = setup_msd2();  log = fopen(fullfile(here, 'q23_log.txt'), 'w');  pr = @(varargin) fprintf2(log, varargin{:});
tau = M.tau;  h = 10;  t0 = 1e-3;  dt = 1e-6;  t = (0:dt:10e-3)';
Tcl = feedback(M.C1*M.P, 1);  PS = feedback(M.P, M.C1);

sim = @(ta, Tm) mjref(t, h, Tm, t0) - (lsim(Tcl, mjref(t, h, Tm, t0), t) + lsim(PS, lsim(M.F, mjref(t + ta, h, Tm, t0), t), t));

%% 1. The four cases for the 1 ms move
cases = [0 180 220 260]*1e-6;  lab = {'no advance', '180 us (wrong estimate)', '220 us (true delay)', '260 us (over-estimate)'};
E = zeros(numel(t), numel(cases));
pr('1 ms move, 0 -> %g um, feedback C1 + F with advance tau_a:\n', h);
pr('  advance             max|e| [um]   RMS e [um]   e at end of move [um]\n');
for k = 1:numel(cases)
    E(:,k) = sim(cases(k), 1e-3);
    [~, ie] = min(abs(t - (t0 + 1e-3)));
    pr('  %-24s %8.3f    %8.4f     %8.3f\n', lab{k}, max(abs(E(:,k))), rms(E(:,k)), E(ie,k));
end
pr('  estimate of the extra peak error for 40 us too little advance: 40 us * max(dr/dt) = %.3f um\n', 40e-6*1.875*h/1e-3);
pr('  difference in peak error between 180 and 220 us in the simulation: %.3f um\n\n', max(abs(E(:,2))) - max(abs(E(:,3))));

%% 2. Sweep of the advance: where is the best value?
ta = (0:10:450)*1e-6;  pk = zeros(size(ta));  rm = pk;
for k = 1:numel(ta), e = sim(ta(k), 1e-3); pk(k) = max(abs(e)); rm(k) = rms(e); end
[~, ib] = min(rm);  [~, ip] = min(pk);
pr('Sweep of tau_a: lowest RMS error at %.0f us (%.4f um), lowest peak at %.0f us (%.3f um)\n', ta(ib)*1e6, rm(ib), ta(ip)*1e6, pk(ip));
pr('  = plant delay 220 us + lag of the two 3 kHz low-pass filters in F (106 us) = %.0f us\n', (tau + 2/(2*pi*M.fLP))*1e6);

%% 3. Dependence on the reference: faster moves suffer more
pr('\nPeak error for 180 us vs 220 us advance, for different move times:\n  Tm [ms]  max|e| 180us  max|e| 220us  increase\n');
for Tm = [0.6 1 2 5]*1e-3
    a = max(abs(sim(180e-6, Tm)));  b = max(abs(sim(220e-6, Tm)));
    pr('  %5.1f    %9.3f    %9.3f     %6.3f um\n', Tm*1e3, a, b, a - b);
end

%% 4. Frequency domain + hand calculation at 100 Hz
f = logspace(0, 4, 3000)';  H = @(G) squeeze(freqresp(G, 2*pi*f));
S = 1./(1 + H(M.C1*M.P));  P0F = H(M.P0*M.F);
Ef = @(dtau) abs(S.*(1 - P0F.*exp(-1j*2*pi*f*dtau)));
fig = newfig(17, 15);
subplot(2,1,1);
loglog(f, abs(S), 'Color', [.6 .6 .6], 'LineWidth', 1.2); hold on;
loglog(f, Ef(40e-6), 'Color', [.85 .33 .10], 'LineWidth', 1.4);
loglog(f, Ef(0), 'Color', [0 .45 .74], 'LineWidth', 1.4);
loglog(f, Ef(-40e-6), '--', 'Color', [.47 .67 .19], 'LineWidth', 1.2);
grid on; xlim([1 1e4]); ylim([1e-5 3]); ylabel('|e/r|');
legend('feedback only (S)', 'advance 180 \mus (\Delta\tau = 40 \mus)', 'advance 220 \mus', 'advance 260 \mus', 'Location', 'southeast');
title('Reference \rightarrow error with a wrong delay estimate');
subplot(2,1,2);
plot(t*1e3, E(:,1), 'Color', [.6 .6 .6], 'LineWidth', 1.2); hold on;
plot(t*1e3, E(:,2), 'Color', [.85 .33 .10], 'LineWidth', 1.4);
plot(t*1e3, E(:,3), 'Color', [0 .45 .74], 'LineWidth', 1.4);
plot(t*1e3, E(:,4), '--', 'Color', [.47 .67 .19], 'LineWidth', 1.2); grid on; xlim([0.5 4]);
xlabel('time [ms]'); ylabel('e = r - y [\mum]'); legend(lab, 'Location', 'northeast');
title('1 ms move of 10 \mum: tracking error for each advance');
savefig2(fig, fullfile(here, 'q23_mismatch.png'));

fig = newfig(17, 8);
plot(ta*1e6, pk, 'Color', [.85 .33 .10], 'LineWidth', 1.4); hold on;
plot(ta*1e6, rm*4, 'Color', [0 .45 .74], 'LineWidth', 1.4); grid on;
xline(180, 'k:', '180'); xline(220, 'k:', '220'); xline(ta(ib)*1e6, 'k--', sprintf('%.0f', ta(ib)*1e6));
xlabel('time advance \tau_a [\mus]'); ylabel('[\mum]'); legend('max|e|', '4 \times RMS e', 'Location', 'north');
title('Tracking error against the chosen advance (plant delay 220 \mus)');
savefig2(fig, fullfile(here, 'q23_sweep.png'));

i100 = find(f >= 100, 1);
pr('\nHand check at 100 Hz: |S| = %.4f, |1 - e^{-j w 40us}| = 2 sin(pi*100*40e-6) = %.5f\n', abs(S(i100)), 2*sin(pi*100*40e-6));
e40 = Ef(40e-6);  e0 = Ef(0);
pr('  with P0F ~ 1: |e/r| ~ %.5f;  exact with P0F: 180 us %.5f, 220 us %.5f\n', abs(S(i100))*2*sin(pi*100*40e-6), e40(i100), e0(i100));
fclose(log);

function fprintf2(fid, varargin)
    fprintf(varargin{:});  fprintf(fid, varargin{:});
end
