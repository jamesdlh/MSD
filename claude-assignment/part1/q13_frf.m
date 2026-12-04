%% Q1.3  Estimating the frequency responses, and how far to trust them
% -------------------------------------------------------------------------
% WHAT THIS SCRIPT DOES (step by step)
%   Step 1  Load r, e, u, y and remove the mean of every signal.
%           (Why: r has a 0.5 V offset. With a Hann window the DC power
%            leaks into the first frequency bins and spoils them.)
%   Step 2  Estimate three closed-loop frequency responses with tfestimate
%           (H1 estimator = cross-spectrum / auto-spectrum of r):
%               r -> e   = S  (sensitivity)
%               r -> u   = CS (control sensitivity)
%               r -> y   = T  (complementary sensitivity)
%           and the coherence of each.  Done for TWO window lengths:
%               setting A: nwin = 2^12 = 4096  samples (df = 8.1 Hz, many averages)
%               setting B: nwin = 2^15 = 32768 samples (df = 1.0 Hz, fewer averages)
%   Step 3  Compute the random error of each estimate from the coherence:
%               eps = sqrt(1-coh) / (sqrt(coh) * sqrt(2*nAvg))   (Bendat & Piersol)
%           eps = relative standard deviation of |H|.  eps = 0.1 means +-0.8 dB.
%   Step 4  Plot the three responses (setting B) + coherence.
%   Step 5  Plot the most useful comparison of A vs B: the resonance region
%           of T (300-1500 Hz) and the low-frequency region of S.
%   Step 6  Save everything for Q1.4 - Q1.6.
% OUTPUT
%   figures/q13_frf.png, figures/q13_compare.png
%   results/frf.mat, results/q13_log.txt
% -------------------------------------------------------------------------
clearvars; close all;
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))), 'common'));
P = msdPaths();
logFile = fullfile(P.results, 'q13_log.txt'); if exist(logFile,'file'), delete(logFile); end
diary(logFile); diary on;
fprintf('==== Q1.3  Frequency-response estimates ====\n');

%% Step 1 - load and remove the mean
S  = loadData();
r  = S.r - mean(S.r);   e = S.e - mean(S.e);
u  = S.u - mean(S.u);   y = S.y - mean(S.y);
fprintf('Sampling: Ts = 30 us -> fs = %.1f Hz, Nyquist frequency = %.1f Hz\n', S.fs, S.fs/2);
fprintf('Record length N = %d samples = %.2f s (whole record used)\n', S.N, S.N*S.Ts);

%% Step 2 - estimate S, CS, T for two window lengths
settings = struct('name', {'A', 'B'}, 'nwin', {2^12, 2^15});
for k = 1:2
    nw = settings(k).nwin;
    [Hre, cre, f] = frfEstimate(r, e, nw, S.fs);
    [Hru, cru]    = frfEstimate(r, u, nw, S.fs);
    [Hry, cry]    = frfEstimate(r, y, nw, S.fs);
    nAvg = floor((S.N - nw/2) / (nw/2));            % number of 50%-overlapping segments
    epsf = @(c) sqrt(1-c) ./ (sqrt(c) * sqrt(2*nAvg));
    settings(k).f = f;  settings(k).nAvg = nAvg;  settings(k).df = S.fs/nw;
    settings(k).S = Hre; settings(k).CS = Hru; settings(k).T = Hry;
    settings(k).cohS = cre; settings(k).cohCS = cru; settings(k).cohT = cry;
    settings(k).epsS = epsf(cre); settings(k).epsCS = epsf(cru); settings(k).epsT = epsf(cry);
    fprintf(['\nSetting %s: Hann window %d samples (%.3f s), 50%% overlap, nfft = %d\n' ...
             '           frequency resolution df = %.2f Hz, number of averages = %d\n' ...
             '           frequencies from df = %.2f Hz up to fs/2 = %.0f Hz\n'], ...
             settings(k).name, nw, nw*S.Ts, nw, S.fs/nw, nAvg, S.fs/nw, S.fs/2);
end

%% Step 3 - print a table at important frequencies (setting B) + random errors
B = settings(2);  A = settings(1);
fprintf('\nSetting B values (|H| in dB, phase in deg, coherence, random error eps):\n');
fprintf('%8s | %-27s | %-27s | %-27s\n', 'f [Hz]', 'S = r->e', 'CS = r->u', 'T = r->y');
for fq = [2 5 10 20 50 100 200 300 500 600 700 800 1000 1500 2000 3000 4000 6000 10000]
    [~, i] = min(abs(B.f - fq));
    fprintf('%8.0f | %6.1f %7.1f %.2f %5.3f | %6.1f %7.1f %.2f %5.3f | %6.1f %7.1f %.2f %5.3f\n', B.f(i), ...
        db(B.S(i)), angle(B.S(i))*180/pi, B.cohS(i), B.epsS(i), ...
        db(B.CS(i)), angle(B.CS(i))*180/pi, B.cohCS(i), B.epsCS(i), ...
        db(B.T(i)), angle(B.T(i))*180/pi, B.cohT(i), B.epsT(i));
end

% Key numbers that describe the closed loop
for k = 1:2
    X = settings(k);
    band = X.f > 300 & X.f < 1500;
    [pk, ip] = max(abs(X.T(band)));  fb = X.f(band);
    inSweep = X.f > 1 & X.f < 9000;           % r only has power up to ~9.5 kHz (end of sweep)
    Sx = abs(X.S); Sx(~inSweep) = 0;
    [Spk, iS] = max(Sx);
    i3 = find(abs(X.T) < 1/sqrt(2) & X.f > 20, 1, 'first');
    i0 = find(abs(X.S) >= 1 & X.f > 5, 1, 'first');
    fprintf(['\nSetting %s: |T| peak in 300-1500 Hz = %.1f dB at %.1f Hz (coherence there %.2f)\n' ...
             '           max|S| = %.2f dB at %.0f Hz   (this is the measured modulus margin)\n' ...
             '           |T| first drops below -3 dB at %.0f Hz (closed-loop bandwidth)\n' ...
             '           |S| first reaches 0 dB at %.0f Hz\n'], ...
             X.name, db(pk), fb(ip), X.cohT(find(band,1)+ip-1), db(Spk), X.f(iS), X.f(i3), X.f(i0));
end
% low-frequency slope of |S| (expected +20 dB/decade for one integrator in the loop)
i5 = find(B.f >= 5, 1); i50 = find(B.f >= 50, 1);
fprintf('\nSlope of |S| between 5 and 50 Hz: %.1f dB/decade\n', db(B.S(i50)) - db(B.S(i5)));
% Frequency bands where all three coherences are above 0.8 (setting B)
trust = B.cohT > 0.8 & B.cohCS > 0.8 & B.cohS > 0.8 & B.f < 9000;
d = diff([0; trust; 0]);  i0 = find(d == 1);  i1 = find(d == -1) - 1;
keep = (i1 - i0) >= 10;                          % ignore bands shorter than 10 bins
fprintf('Bands where coherence > 0.8 for S, CS and T (setting B):\n');
fprintf('   %7.0f - %7.0f Hz\n', [B.f(i0(keep)) B.f(i1(keep))]');
low = B.f > 550 & B.f < 950;
fprintf('600-900 Hz region: median coherence T %.2f, CS %.2f -> random error eps_T %.2f (A) vs %.2f (B)\n', ...
        median(B.cohT(low)), median(B.cohCS(low)), ...
        median(A.epsT(A.f > 550 & A.f < 950)), median(B.epsT(low)));
hi = B.f > 6000;
fprintf('Above 6 kHz: median coherence T %.2f -> y is mostly sensor noise / quantisation there\n', median(B.cohT(hi)));

%% Step 4 - figure with the three responses (setting B)
col = lines(3);
fig = newFig(17, 19);
subplot(3,1,1);
semilogx(B.f, db(B.S), 'Color', col(1,:)); hold on;
semilogx(B.f, db(B.CS), 'Color', col(2,:));
semilogx(B.f, db(B.T), 'Color', col(3,:));
ylabel('magnitude [dB]'); xlim([1 S.fs/2]); ylim([-70 20]);
legend('S: r \rightarrow e', 'CS: r \rightarrow u', 'T: r \rightarrow y', 'Location', 'southwest');
title(sprintf('Closed-loop frequency responses (Hann %d, df = %.1f Hz, %d averages)', 2^15, B.df, B.nAvg));
subplot(3,1,2);
semilogx(B.f, angle(B.S)*180/pi, '.', 'Color', col(1,:), 'MarkerSize', 3); hold on;
semilogx(B.f, angle(B.CS)*180/pi, '.', 'Color', col(2,:), 'MarkerSize', 3);
semilogx(B.f, angle(B.T)*180/pi, '.', 'Color', col(3,:), 'MarkerSize', 3);
ylabel('phase [deg]'); xlim([1 S.fs/2]); ylim([-180 180]); yticks(-180:90:180);
subplot(3,1,3);
semilogx(B.f, B.cohS, 'Color', col(1,:)); hold on;
semilogx(B.f, B.cohCS, 'Color', col(2,:));
semilogx(B.f, B.cohT, 'Color', col(3,:));
yline(0.8, 'k--', 'coherence 0.8');
xlabel('frequency [Hz]'); ylabel('coherence [-]'); xlim([1 S.fs/2]); ylim([0 1.05]);
saveFig(fig, 'q13_frf');

%% Step 5 - comparison of the two settings (the most useful view)
fig = newFig(17, 15);
subplot(2,2,1);
semilogx(A.f, db(A.T), 'o-', 'MarkerSize', 3); hold on;
semilogx(B.f, db(B.T), '-');
xlim([300 1500]); ylim([-40 0]); ylabel('|T| [dB]');
title('T around the resonance'); legend('A: df = 8.1 Hz', 'B: df = 1.0 Hz', 'Location', 'southwest');
subplot(2,2,3);
semilogx(A.f, A.cohT, 'o-', 'MarkerSize', 3); hold on;
semilogx(B.f, B.cohT, '-');
xlim([300 1500]); ylim([0 1.05]); xlabel('frequency [Hz]'); ylabel('coherence r\rightarrowy');
subplot(2,2,2);
semilogx(A.f, db(A.S), 'o-', 'MarkerSize', 3); hold on;
semilogx(B.f, db(B.S), '-');
xlim([1 100]); ylim([-50 5]); ylabel('|S| [dB]');
title('S at low frequency');
subplot(2,2,4);
semilogx(A.f, A.cohS, 'o-', 'MarkerSize', 3); hold on;
semilogx(B.f, B.cohS, '-');
xlim([1 100]); ylim([0 1.05]); xlabel('frequency [Hz]'); ylabel('coherence r\rightarrowe');
saveFig(fig, 'q13_compare');

%% Step 6 - save
frf.A = A; frf.B = B; frf.fs = S.fs; %#ok<STRNU>
save(fullfile(P.results, 'frf.mat'), '-struct', 'frf');
fprintf('\nSaved results/frf.mat\n');
diary off;

function d = db(x), d = 20*log10(abs(x)); end
