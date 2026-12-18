%% Question 1.1 - Look before you compute, and predict
% Time plots of d and n, their dominant frequency components (amplitude spectrum
% from the FFT, NOT a PSD), and |S|, |PS| of C1 at those frequencies.
% The prediction is made from these numbers only, before any PSD is computed.
clearvars; close all;
here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..', 'common'));
M = setup_msd2();  log = fopen(fullfile(here, 'q11_log.txt'), 'w');  pr = @(varargin) fprintf2(log, varargin{:});

%% 1. Time plots
fig = newfig(17, 13);
subplot(3,1,1); plot(M.t*1e3, M.d, 'Color', [0 .45 .74]); grid on; ylabel('d [V]'); xlim([0 300]);
title('Process disturbance d (whole record, 0.3 s)');
subplot(3,1,2); plot(M.t*1e3, M.n, 'Color', [.85 .33 .10]); grid on; ylabel('n [\mum]'); xlim([0 300]); xlabel('time [ms]');
title('Sensor noise n (whole record)');
subplot(3,1,3); k = M.t <= 5e-3;
X20 = [sin(2*pi*20*M.t) cos(2*pi*20*M.t) ones(size(M.t))];      % least-squares 20 Hz fit
rd = M.d - X20*(X20\M.d);  rn = M.n - X20*(X20\M.n);
plot(M.t(k)*1e3, rd(k), 'Color', [0 .45 .74]); hold on;
plot(M.t(k)*1e3, rn(k), 'Color', [.85 .33 .10]); grid on;
xlabel('time [ms]'); ylabel('rest'); legend('d [V]', 'n [\mum]', 'Location', 'eastoutside');
title('First 5 ms with the 20 Hz sine removed: 2 kHz / 1.48 kHz lines plus noise');
savefig2(fig, fullfile(here, 'q11_time.png'));

%% 2. Amplitude spectrum (single-sided, amplitude of each sine)
N = numel(M.d);  f = (0:N/2)'*M.fs/N;
Ad = ampspec(M.d);  An = ampspec(M.n);
fig = newfig(17, 10);
loglog(f(2:end), Ad(2:end), 'Color', [0 .45 .74]); hold on;
loglog(f(2:end), An(2:end), 'Color', [.85 .33 .10]); grid on;
xlim([3 M.fs/2]); xlabel('frequency [Hz]'); ylabel('amplitude [V] or [\mum]');
legend('d [V]', 'n [\mum]', 'Location', 'southwest'); title('Amplitude spectrum (FFT of the whole record, df = 3.33 Hz)');

% dominant components: clear peaks above the flat (white) floor
peaks = [20 1480 2000];
for fp = peaks
    [~, i] = min(abs(f - fp));
    text(f(i), max(Ad(i), An(i))*1.6, sprintf('%g Hz', fp), 'HorizontalAlignment', 'center');
end
savefig2(fig, fullfile(here, 'q11_spectrum.png'));

pr('Dominant components (amplitude, phase of the sine):\n');
pr('  f [Hz]     d [V]     n [um]   phase(n)-phase(d) [deg]\n');
X = fft(M.d - mean(M.d));  Y = fft(M.n - mean(M.n));
for fp = peaks
    [~, i] = min(abs(f - fp));
    pr('  %6g   %7.3f   %7.3f   %7.1f\n', fp, Ad(i), An(i), rad2deg(angle(Y(i)/X(i))));
end
floor_d = median(Ad(2:end));  floor_n = median(An(2:end));
pr('White floor (median amplitude per bin): d %.4f V, n %.4f um\n', floor_d, floor_n);
pr('RMS of whole records: d %.3f V, n %.3f um\n', std(M.d, 1), std(M.n, 1));
% RMS of the white part only (everything except the three tones)
mask = true(size(f)); mask(1) = false;
for fp = peaks, [~, i] = min(abs(f - fp)); mask(i) = false; end
pr('RMS of the broadband part: d %.3f V, n %.3f um\n\n', sqrt(sum(Ad(mask).^2)/2), sqrt(sum(An(mask).^2)/2));

%% 3. Sensitivities of C1 at the dominant frequencies
fr = logspace(0, log10(M.fs/2), 3000)';
L  = squeeze(freqresp(M.C1*M.P, 2*pi*fr));  S = 1./(1+L);  P = squeeze(freqresp(M.P, 2*pi*fr));
fig = newfig(17, 10);
loglog(fr, abs(S), 'Color', [.85 .33 .10], 'LineWidth', 1.3); hold on;
loglog(fr, abs(P.*S), 'Color', [0 .45 .74], 'LineWidth', 1.3); grid on;
xline(peaks, 'k:'); xlim([1 M.fs/2]); ylim([1e-4 20]);
xlabel('frequency [Hz]'); ylabel('magnitude');
legend('|S|: n \rightarrow y  [-]', '|PS|: d \rightarrow y  [\mum/V]', 'Location', 'southwest');
title('C_1: closed-loop functions that carry n and d to the measured output y');
savefig2(fig, fullfile(here, 'q11_sensitivities.png'));

pr('C1 at the dominant frequencies, and the predicted amplitude in y:\n');
pr('  f [Hz]    |S|      |PS| [um/V]   d-part [um]   n-part [um]\n');
pred = zeros(numel(peaks), 2);
for j = 1:numel(peaks)
    w  = 2*pi*peaks(j);  [~, i] = min(abs(f - peaks(j)));
    Lj = squeeze(freqresp(M.C1*M.P, w));  Sj = 1/(1+Lj);  PSj = squeeze(freqresp(M.P, w))*Sj;
    pred(j,:) = [abs(PSj)*Ad(i), abs(Sj)*An(i)];
    pr('  %6g   %6.3f   %9.4f     %9.4f     %9.4f\n', peaks(j), abs(Sj), abs(PSj), pred(j,1), pred(j,2));
end
pr('Predicted RMS per tone (amplitude/sqrt2), uncorrelated: d %.3f um, n %.3f um\n', ...
   norm(pred(:,1))/sqrt(2), norm(pred(:,2))/sqrt(2));
% broadband part: white floor through |S| and |PS| over the whole band
pr('Broadband n through |S| ~ 1 above crossover: about %.3f um RMS (rough)\n', sqrt(sum(An(mask).^2)/2));
fclose(log);

function A = ampspec(x)
% single-sided amplitude spectrum: the amplitude of the sine in each bin
    N = numel(x);  X = abs(fft(x - mean(x)))/N;
    A = X(1:N/2+1) .* [1; 2*ones(N/2-1,1); 1];
end
function fprintf2(fid, varargin)
    fprintf(varargin{:});  fprintf(fid, varargin{:});
end
