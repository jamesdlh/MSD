%% Question 1.3 - Design C2, compare it with C1, decide what to do next
% Goal: |PS| at 20 Hz (d -> stage position x) at least 5x smaller than with C1,
% while GM >= 6 dB, PM >= 30 deg, MM <= 6 dB and max|S| (n -> y) < 1.5.
% C2 = C1 * anti-notch at 20 Hz (common/c2_design.m).
clearvars; close all;
here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..', 'common'));
M = setup_msd2();  log = fopen(fullfile(here, 'q13_log.txt'), 'w');  pr = @(varargin) fprintf2(log, varargin{:});
s = tf('s');  w20 = 2*pi*20;
[C2, A] = c2_design(M);
PSat = @(C, w) abs(squeeze(freqresp(feedback(M.P, C), w)));

%% 1. Design choice: why an anti-notch and not an extra integrator
pr('Options considered (reduction of |PS| at 20 Hz, and the noise requirement max|S| < 1.5):\n');
for fi = [20 40 60 80]
    C = M.C1*(s + 2*pi*fi)/s;  m = margins_msd2(C, M.P);
    pr('  extra integrator, zero at %2d Hz: reduction %.2f, PM %.1f, max|S| %.3f, all ok %d\n', fi, PSat(M.C1,w20)/PSat(C,w20), m.PM, m.Smax, m.ok);
end
for zz = [0.3 0.5 0.7 1.0]
    for r = [5 8]
        C = M.C1*(s^2 + 2*zz*w20*s + w20^2)/(s^2 + 2*zz/r*w20*s + w20^2);  m = margins_msd2(C, M.P);
        pr('  anti-notch zz %.1f, depth %d: reduction %.2f, PM %.1f, max|S| %.3f, all ok %d\n', zz, r, PSat(M.C1,w20)/PSat(C,w20), m.PM, m.Smax, m.ok);
    end
end

%% 2. Requirements for C1 and C2
m1 = margins_msd2(M.C1, M.P);  m2 = margins_msd2(C2, M.P);
pr('\nRequirement           C1        C2       limit\n');
pr('crossover [Hz]     %7.1f   %7.1f\n', m1.fc, m2.fc);
pr('GM [dB]            %7.2f   %7.2f    >= 6\n', m1.GM, m2.GM);
pr('PM [deg]           %7.1f   %7.1f    >= 30\n', m1.PM, m2.PM);
pr('MM = max|S| [dB]   %7.2f   %7.2f    <= 6\n', m1.MM, m2.MM);
pr('max|S| (n->y)      %7.3f   %7.3f    < 1.5   (at %.0f / %.0f Hz)\n', m1.Smax, m2.Smax, m1.fS, m2.fS);
pr('all met            %7d   %7d\n', m1.ok, m2.ok);
pr('Closed loop stable (Pade 10 only for this check): C1 %d, C2 %d\n', ...
   isstable(feedback(pade(M.C1*M.P, 10), 1)), isstable(feedback(pade(C2*M.P, 10), 1)));
pr('|PS(20 Hz)|: C1 %.5f, C2 %.5f um/V -> reduction %.2fx (required >= 5)\n', PSat(M.C1,w20), PSat(C2,w20), PSat(M.C1,w20)/PSat(C2,w20));
% robustness of the reduction to a drifting disturbance frequency
for fd = [18 19 19.5 20.5 21 22]
    pr('   if the disturbance were at %4.1f Hz: reduction %.2fx\n', fd, PSat(M.C1,2*pi*fd)/PSat(C2,2*pi*fd));
end

%% 3. Frequency responses: C, S, PS, T
f  = logspace(0, log10(M.fs/2), 4000)';
H  = @(G) squeeze(freqresp(G, 2*pi*f));
S1 = 1./(1 + H(M.C1*M.P));  S2 = 1./(1 + H(C2*M.P));  Pf = H(M.P);
fig = newfig(17, 17);
subplot(3,1,1); loglog(f, abs(H(M.C1)), 'Color', [.6 .6 .6], 'LineWidth', 1.3); hold on;
loglog(f, abs(H(C2)), 'Color', [0 .45 .74], 'LineWidth', 1.3); grid on; xlim([1 M.fs/2]);
ylabel('|C| [V/\mum]'); legend('C_1', 'C_2 = C_1 \times anti-notch', 'Location', 'southwest'); title('Controllers');
subplot(3,1,2); loglog(f, abs(Pf.*S1), 'Color', [.6 .6 .6], 'LineWidth', 1.3); hold on;
loglog(f, abs(Pf.*S2), 'Color', [0 .45 .74], 'LineWidth', 1.3); grid on; xlim([1 M.fs/2]); xline(20, 'k:');
ylabel('|PS| [\mum/V]'); title('Process sensitivity d \rightarrow x (and d \rightarrow y)');
subplot(3,1,3); semilogx(f, 20*log10(abs(S1)), 'Color', [.6 .6 .6], 'LineWidth', 1.3); hold on;
semilogx(f, 20*log10(abs(S2)), 'Color', [0 .45 .74], 'LineWidth', 1.3);
semilogx(f, 20*log10(abs(1 - S2)), '--', 'Color', [.85 .33 .10], 'LineWidth', 1.1);
yline(20*log10(1.5), 'r-', '1.5'); grid on; xlim([1 M.fs/2]); ylim([-50 10]); xline(20, 'k:');
xlabel('frequency [Hz]'); ylabel('[dB]'); legend('|S| C_1', '|S| C_2', '|T| C_2', '', 'Location', 'southeast');
title('Sensitivity n \rightarrow y and complementary sensitivity n \rightarrow x');
savefig2(fig, fullfile(here, 'q13_sensitivities.png'));

% zoom: where is the improvement paid for?
fz = linspace(5, 80, 3000)';  Hz = @(G) squeeze(freqresp(G, 2*pi*fz));
S1z = 1./(1 + Hz(M.C1*M.P));  S2z = 1./(1 + Hz(C2*M.P));
fig = newfig(17, 8);
plot(fz, abs(S2z)./abs(S1z), 'Color', [0 .45 .74], 'LineWidth', 1.4); hold on; grid on;
yline(1, 'k-'); yline(1/5, 'r--', '1/5');
xlabel('frequency [Hz]'); ylabel('|S_2| / |S_1|  (= |PS_2|/|PS_1|)');
title('Effect of the anti-notch: 8x less at 20 Hz, up to 4 % more above 45 Hz');
savefig2(fig, fullfile(here, 'q13_ratio_zoom.png'));
[mx, im] = max(abs(S2z)./abs(S1z));
pr('Largest increase of |S| next to the notch: %.2fx at %.1f Hz\n', mx, fz(im));

%% 4. Error budget with C2, CPS compared with C1
B1 = deb_budget(M, M.C1);  B2 = deb_budget(M, C2);  fb = B1.f;
fig = newfig(17, 10);
semilogx(fb(2:end), B1.CPS_y_coh(2:end), 'Color', [.6 .6 .6], 'LineWidth', 1.5); hold on;
semilogx(fb(2:end), B2.CPS_y_coh(2:end), 'Color', [0 .45 .74], 'LineWidth', 1.5);
semilogx(fb(2:end), B2.CPS_yd(2:end), ':', 'Color', [0 .45 .74], 'LineWidth', 1.2);
semilogx(fb(2:end), B2.CPS_yn(2:end), ':', 'Color', [.85 .33 .10], 'LineWidth', 1.2);
grid on; xlim([3 M.fs/2]); xlabel('frequency [Hz]'); ylabel('CPS of y [\mum^2]');
legend('total, C_1', 'total, C_2', 'C_2: d only', 'C_2: n only', 'Location', 'northwest');
title(sprintf('Measured output: %.3f \\mum RMS (C_1) \\rightarrow %.3f \\mum RMS (C_2)', B1.rms_y_coh, B2.rms_y_coh));
savefig2(fig, fullfile(here, 'q13_cps_compare.png'));

step = @(CPS, f0) CPS(find(fb >= f0+2, 1)) - CPS(find(fb >= f0-2, 1) - 1);
pr('\nBudget of the measured output y [um RMS]       C1        C2\n');
pr('  d only                                    %7.4f   %7.4f\n', B1.rms_d, B2.rms_d);
pr('  n only                                    %7.4f   %7.4f\n', B1.rms_n, B2.rms_n);
pr('  total, uncorrelated (RSS)                 %7.4f   %7.4f\n', B1.rms_y, B2.rms_y);
pr('  total, coherent (real phases)             %7.4f   %7.4f\n', B1.rms_y_coh, B2.rms_y_coh);
pr('  true stage position x = PS d - T n        %7.4f   %7.4f\n', B1.rms_x, B2.rms_x);
pr('CPS steps [um^2] (coherent total):            C1        C2\n');
tot1 = 0; tot2 = 0;
for f0 = [20 1480 2000]
    a = step(B1.CPS_y_coh, f0);  b = step(B2.CPS_y_coh, f0);  tot1 = tot1 + a;  tot2 = tot2 + b;
    pr('  %5g Hz                                 %8.5f  %8.5f\n', f0, a, b);
end
pr('  broadband rest                           %8.5f  %8.5f\n', B1.CPS_y_coh(end)-tot1, B2.CPS_y_coh(end)-tot2);
pr('  of which 400-700 Hz (|PS| peak of the 490 Hz mode, d only): C1 %.5f, C2 %.5f\n', ...
   bandpow(B1, 400, 700), bandpow(B2, 400, 700));

% stage position at 20 Hz: the sensor noise is followed
i20 = find(abs(fb - 20) < 1e-6);
pr('\nAt 20 Hz the stage FOLLOWS the sensor noise: |T| = %.3f (C1), %.4f (C2),\n', abs(B1.T(i20)), abs(B2.T(i20)));
pr('  so x has about %.2f um amplitude from n alone - no controller can remove this.\n', 5.0*abs(B2.T(i20)));
fclose(log);

function p = bandpow(B, f1, f2)
    k = B.f >= f1 & B.f <= f2;  p = sum(B.Phi_yd(k))*B.df;
end
function fprintf2(fid, varargin)
    fprintf(varargin{:});  fprintf(fid, varargin{:});
end
