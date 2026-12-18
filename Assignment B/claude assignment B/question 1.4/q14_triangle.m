%% Question 1.4 - What if d is a triangular wave instead of a sine?
% Only d acts: a triangle wave at 20 Hz with peak A = amplitude of the 20 Hz component of d.
% The question only asks for the method; this script backs the reasoning with numbers:
%   1. Fourier series: odd harmonics k*20 Hz with amplitude 8A/(pi^2 k^2).
%   2. Each harmonic through |PS(j k w0)| for C1 and C2.
%   3. Combine: RMS by adding powers (harmonics are orthogonal), peak by adding with phase.
%   4. Check with a time simulation of the loop (exact delay), steady state.
clearvars; close all;
here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..', 'common'));
M = setup_msd2();  log = fopen(fullfile(here, 'q14_log.txt'), 'w');  pr = @(varargin) fprintf2(log, varargin{:});
C2 = c2_design(M);
A = 10.003;  f0 = 20;  K = 1:2:199;                       % odd harmonics up to 3980 Hz
a = 8*A./(pi^2*K.^2) .* (-1).^((K-1)/2);                  % sine amplitudes (signed)
PS1 = squeeze(freqresp(feedback(M.P, M.C1), 2*pi*f0*K)).';
PS2 = squeeze(freqresp(feedback(M.P, C2),   2*pi*f0*K)).';
y1 = abs(a.*PS1);  y2 = abs(a.*PS2);                      % amplitude in x (and y) per harmonic

pr('Triangle, peak %.3f V at %g Hz. Fundamental amplitude 8A/pi^2 = %.3f V (%.0f %% of A)\n', A, f0, 8*A/pi^2, 800/pi^2);
pr('Power in the fundamental: %.2f %% of the triangle power\n\n', 100*(8/pi^2)^2/2/(A^2/3)*A^2);
pr('  k   f [Hz]   |a_k| [V]   |PS| C1    |PS| C2   x-amp C1 [um]  x-amp C2 [um]  ratio\n');
for j = 1:6
    pr('%3d  %6g   %8.4f   %8.5f  %8.5f   %9.5f      %9.5f    %5.2f\n', K(j), f0*K(j), abs(a(j)), abs(PS1(j)), abs(PS2(j)), y1(j), y2(j), y1(j)/y2(j));
end
rms1 = sqrt(sum(y1.^2)/2);  rms2 = sqrt(sum(y2.^2)/2);
pr('\nRMS (powers added, harmonics orthogonal):  C1 %.4f um, C2 %.4f um  -> reduction %.2fx\n', rms1, rms2, rms1/rms2);
pr('RMS of the sine-only case (1.3):            C1 %.4f um, C2 %.4f um  -> reduction %.2fx\n', ...
   abs(PS1(1))*A/sqrt(2), abs(PS2(1))*A/sqrt(2), abs(PS1(1))/abs(PS2(1)));
pr('Share of the C2 error power from harmonics k >= 3: %.0f %%\n', 100*(1 - y2(1)^2/sum(y2.^2)));

% peak: add the harmonics with their phase (one period, steady state)
t  = linspace(0, 1/f0, 4001)';
x1 = sin(2*pi*f0*t*K + angle(PS1)) * (a.*abs(PS1)).';
x2 = sin(2*pi*f0*t*K + angle(PS2)) * (a.*abs(PS2)).';
pr('Peak |x| from the Fourier sum:  C1 %.4f um, C2 %.4f um -> reduction %.2fx\n', max(abs(x1)), max(abs(x2)), max(abs(x1))/max(abs(x2)));
pr('Upper bound "sum of amplitudes": C1 %.4f, C2 %.4f um\n', sum(y1), sum(y2));

%% Check: time simulation with a real triangle (exact delay, 10 periods, last one used)
dt = 2e-6;  ts = (0:dt:10/f0)';
d  = A*sawtooth(2*pi*f0*ts + pi/2, 0.5);                  % triangle, peak A
xs1 = lsim(feedback(M.P, M.C1), d, ts);  xs2 = lsim(feedback(M.P, C2), d, ts);
L = ts >= 9/f0;
pr('Time simulation (last period): C1 peak %.4f, RMS %.4f; C2 peak %.4f, RMS %.4f um\n', ...
   max(abs(xs1(L))), rms(xs1(L)), max(abs(xs2(L))), rms(xs2(L)));
pr('  reduction: peak %.2fx, RMS %.2fx\n', max(abs(xs1(L)))/max(abs(xs2(L))), rms(xs1(L))/rms(xs2(L)));

fig = newfig(17, 13);
subplot(2,1,1);
stem(f0*K(1:10), abs(a(1:10)), 'filled', 'Color', [.3 .3 .3]); grid on; set(gca, 'YScale', 'log');
xlabel('frequency [Hz]'); ylabel('|a_k| [V]'); title('Triangle d: odd harmonics, amplitude 8A/(\pi^2k^2)');
subplot(2,1,2);
plot((ts(L)-ts(find(L,1)))*1e3, xs1(L), 'Color', [.6 .6 .6], 'LineWidth', 1.4); hold on;
plot((ts(L)-ts(find(L,1)))*1e3, xs2(L), 'Color', [0 .45 .74], 'LineWidth', 1.4); grid on;
xlabel('time in one period [ms]'); ylabel('stage position x [\mum]');
legend(sprintf('C_1 (peak %.3f \\mum)', max(abs(xs1(L)))), sprintf('C_2 (peak %.3f \\mum)', max(abs(xs2(L)))), 'Location', 'southeast');
title('Response to the triangular d (steady state, exact delay)');
savefig2(fig, fullfile(here, 'q14_triangle.png'));
fclose(log);

function fprintf2(fid, varargin)
    fprintf(varargin{:});  fprintf(fid, varargin{:});
end
