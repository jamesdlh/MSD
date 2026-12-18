%% Question 1.2 - PSDs of d and n, PSD and CPS of the measured output, RMS budget for C1
% Transfer functions (r = 0):   y = PS*d + S*n    (measured output)
% Three independent checks:
%   1. Parseval: sum(PSD)*df equals the variance of the time signal.
%   2. Time-domain simulation of the loop with the recorded d and n (exact 220 us delay).
%   3. Hand calculation at 20 Hz (amplitude * |transfer function|), from question 1.1.
clearvars; close all;
here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..', 'common'));
M = setup_msd2();  log = fopen(fullfile(here, 'q12_log.txt'), 'w');  pr = @(varargin) fprintf2(log, varargin{:});
B = deb_budget(M, M.C1);  f = B.f;

%% 1. PSDs of d and n
fig = newfig(17, 11);
subplot(2,1,1); loglog(f(2:end), B.Phi_d(2:end), 'Color', [0 .45 .74]); grid on; xlim([3 M.fs/2]);
ylabel('\Phi_d [V^2/Hz]'); title('Single-sided PSD of the process disturbance d');
subplot(2,1,2); loglog(f(2:end), B.Phi_n(2:end), 'Color', [.85 .33 .10]); grid on; xlim([3 M.fs/2]);
ylabel('\Phi_n [\mum^2/Hz]'); xlabel('frequency [Hz]'); title('Single-sided PSD of the sensor noise n');
savefig2(fig, fullfile(here, 'q12_psd_inputs.png'));

%% 2. Check 1: Parseval
pr('Check 1, Parseval (sum(PSD)*df against the variance of the record):\n');
pr('  d: %.5f V^2  vs  var %.5f V^2\n', sum(B.Phi_d)*B.df, var(M.d, 1));
pr('  n: %.5f um^2 vs  var %.5f um^2\n\n', sum(B.Phi_n)*B.df, var(M.n, 1));

%% 3. Output PSD and CPS
fig = newfig(17, 14);
subplot(2,1,1);
loglog(f(2:end), B.Phi_yd(2:end), 'Color', [0 .45 .74]); hold on;
loglog(f(2:end), B.Phi_yn(2:end), 'Color', [.85 .33 .10]);
loglog(f(2:end), B.Phi_y(2:end), 'k', 'LineWidth', 1.0); grid on; xlim([3 M.fs/2]);
ylabel('\Phi_y [\mum^2/Hz]'); legend('|PS|^2\Phi_d', '|S|^2\Phi_n', 'total (sum)', 'Location', 'southwest');
title('PSD of the measured output y, controller C_1');
subplot(2,1,2);
semilogx(f(2:end), B.CPS_yd(2:end), 'Color', [0 .45 .74], 'LineWidth', 1.3); hold on;
semilogx(f(2:end), B.CPS_yn(2:end), 'Color', [.85 .33 .10], 'LineWidth', 1.3);
semilogx(f(2:end), B.CPS_y(2:end), 'k', 'LineWidth', 1.5);
semilogx(f(2:end), B.CPS_y_coh(2:end), 'k--', 'LineWidth', 1.2); grid on; xlim([3 M.fs/2]);
xlabel('frequency [Hz]'); ylabel('CPS [\mum^2]');
legend('d only', 'n only', 'total, uncorrelated (RSS)', 'total, with the real phase (coherent)', 'Location', 'northwest');
title('Cumulative power spectrum: each step is one source at one frequency');
savefig2(fig, fullfile(here, 'q12_output_psd_cps.png'));

%% 4. RMS budget
step = @(CPS, f0) CPS(find(f >= f0+2, 1)) - CPS(find(f >= f0-2, 1) - 1);   % jump of the CPS over one bin
pr('RMS budget of the measured output y, C1:\n');
pr('  contribution of d : %.4f um RMS\n', B.rms_d);
pr('  contribution of n : %.4f um RMS\n', B.rms_n);
pr('  total (RSS, uncorrelated d and n): %.4f um RMS\n', B.rms_y);
pr('  total with the real phase relation (coherent): %.4f um RMS\n', B.rms_y_coh);
pr('  (for comparison: true stage position x = PS d - T n: %.4f um RMS)\n\n', B.rms_x);
pr('Steps in the CPS [um^2]:      d-part     n-part     coherent total\n');
tot = 0;
for f0 = [20 1480 2000]
    a = step(B.CPS_yd, f0); b = step(B.CPS_yn, f0); c = step(B.CPS_y_coh, f0);  tot = tot + c;
    pr('  %5g Hz                   %8.5f   %8.5f   %8.5f  (%.0f %% of total power)\n', f0, a, b, c, 100*c/B.CPS_y_coh(end));
end
pr('  broadband rest                                    %8.5f  (%.0f %%)\n\n', B.CPS_y_coh(end) - tot, 100*(1 - tot/B.CPS_y_coh(end)));

%% 5. Is the "uncorrelated" assumption true? Test on the data
i20 = find(abs(f - 20) < 1e-6);  i2k = find(abs(f - 2000) < 1e-6);
for i = [i20 i2k]
    a = B.PS(i)*B.D(i);  b = B.S(i)*B.N(i);
    pr('At %g Hz: phase of n relative to d %.1f deg; in y the d-part and n-part are %.1f deg apart\n', ...
       f(i), rad2deg(angle(B.N(i)/B.D(i))), rad2deg(angle(b/a)));
    pr('   |d-part| %.4f, |n-part| %.4f, |sum| %.4f um (amplitudes)  -> RSS would say %.4f\n', ...
       2*abs(a)/B.N_samples, 2*abs(b)/B.N_samples, 2*abs(a+b)/B.N_samples, 2*hypot(abs(a), abs(b))/B.N_samples);
end
% correlation of the broadband parts (tones removed)
mask = true(size(f)); mask([1 i20 i2k find(abs(f-1480)<1e-6)]) = false;
c = sum(B.D(mask).*conj(B.N(mask))) / sqrt(sum(abs(B.D(mask)).^2)*sum(abs(B.N(mask)).^2));
pr('Correlation coefficient of the broadband parts of d and n: %.3f (0 = uncorrelated)\n\n', abs(c));

%% 6. Check 2: time-domain simulation with the exact delay
dt = 2e-6;  up = round(M.Ts/dt);                         % 15 sub-steps per 30 us sample
dd = repmat(kron(M.d - mean(M.d), ones(up,1)), 3, 1);    % zero-order hold, record repeated 3x
nn = repmat(kron(M.n - mean(M.n), ones(up,1)), 3, 1);    % (the record is periodic in its tones)
tt = (0:numel(dd)-1)'*dt;
y  = lsim(feedback(M.P, M.C1), dd, tt) + lsim(feedback(1, M.C1*M.P), nn, tt);
Nr = numel(M.d)*up;  ys = y(2*Nr+1:3*Nr);              % third copy: steady state
ys = ys(1:up:end);                                       % back to 30 us samples
pr('Check 2, time simulation (exact delay, dt = 2 us, last of 3 repeated records):\n');
pr('  RMS of simulated y: %.4f um  (frequency domain coherent: %.4f, RSS: %.4f)\n', std(ys, 1), B.rms_y_coh, B.rms_y);
fig = newfig(17, 8);
plot(M.t*1e3, ys, 'Color', [.5 .5 .5]); hold on; grid on;
yc = real(ifft([B.PS.*B.D + B.S.*B.N; conj(flipud(B.PS(2:end-1).*B.D(2:end-1) + B.S(2:end-1).*B.N(2:end-1)))]));
plot(M.t*1e3, yc, 'k--');
xlabel('time [ms]'); ylabel('y [\mum]'); xlim([0 300]);
legend('time simulation', 'frequency domain (inverse FFT)', 'Location', 'southeast');
title(sprintf('Measured output with C_1: RMS %.3f \\mum (simulation) vs %.3f \\mum (FFT)', std(ys,1), B.rms_y_coh));
savefig2(fig, fullfile(here, 'q12_time_check.png'));

%% 7. Check 3: hand calculation at 20 Hz (from 1.1)
a20 = 0.4840;  b20 = 0.4203;                               % amplitudes in y, from q11_log.txt
pr('Check 3, by hand at 20 Hz: d-part %.3f/sqrt2 = %.4f um RMS, n-part %.3f/sqrt2 = %.4f um RMS\n', a20, a20/sqrt(2), b20, b20/sqrt(2));
pr('  CPS steps at 20 Hz give %.4f and %.4f um RMS\n', sqrt(step(B.CPS_yd,20)), sqrt(step(B.CPS_yn,20)));
fclose(log);

function fprintf2(fid, varargin)
    fprintf(varargin{:});  fprintf(fid, varargin{:});
end
