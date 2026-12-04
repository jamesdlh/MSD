%% Q1.2  What do the measured signals tell you?
% -------------------------------------------------------------------------
% WHAT THIS SCRIPT DOES (step by step)
%   Step 1  Load r, e, u, y (all in volts, sampled every 30 us).
%   Step 2  Plot r and y over the full 15 s  -> see how the experiment is built.
%   Step 3  Make a spectrogram of r            -> prove WHAT KIND of signal r is.
%   Step 4  Fit the sweep: start/end frequency and sweep rate.
%   Step 5  Zoom into one sweep at 4 moments (20 Hz, 100 Hz, 700 Hz, 3 kHz)
%           -> features of the response that say something about the dynamics.
%   Step 6  Look at the slow 1 Hz part: plot y against u -> hysteresis loop.
%   Step 7  Print the numbers needed for the "5x larger reference" question.
% OUTPUT
%   figures/q12_overview.png, q12_sweep_zoom.png, q12_hysteresis.png
%   results/q12_log.txt (all printed numbers)
% -------------------------------------------------------------------------
clearvars; close all;
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))), 'common'));  % make helpers visible
P = msdPaths();
logFile = fullfile(P.results, 'q12_log.txt'); if exist(logFile,'file'), delete(logFile); end
diary(logFile); diary on;
fprintf('==== Q1.2  Measured signals ====\n');

%% Step 1 - load the data
S  = loadData();
t  = S.t;  r = S.r;  y = S.y;  u = S.u;  e = S.e;
fprintf('Samples N = %d, Ts = %.0f us, fs = %.1f Hz, length = %.2f s\n', S.N, S.Ts*1e6, S.fs, S.N*S.Ts);
fprintf('r : min %.3f  max %.3f  mean %.3f V\n', min(r), max(r), mean(r));
fprintf('y : min %.3f  max %.3f  mean %.3f V\n', min(y), max(y), mean(y));
fprintf('u : min %.3f  max %.3f  mean %.3f V\n', min(u), max(u), mean(u));
fprintf('e : rms %.3f V,  check e = r - y : rms(e-(r-y)) = %.4f V\n', rms(e), rms(e-(r-y)));
fprintf('Resolution (smallest step) of logged signals: r %.2e V, u %.2e V, y %.2e V\n', ...
        min(diff(unique(r))), median(diff(unique(u))), min(diff(unique(y))));

%% Step 2 + 3 - overview: r and y in time, and the spectrogram of r
nw = 2048;                                   % 61 ms window for the spectrogram
[Ssp, Fsp, Tsp] = spectrogram(r - mean(r), hann(nw), 3*nw/4, nw, S.fs);
PdB = 10*log10(abs(Ssp).^2 + 1e-12);

fig = newFig(17, 14);
subplot(2,1,1);
plot(t, r, 'Color', [0 0.45 0.74]); hold on;
plot(t, y, 'Color', [0.85 0.33 0.10]);
xlabel('time [s]'); ylabel('signal [V]'); xlim([0 5.2]);   % 1 Hz part + first two sweeps (the rest repeats)
legend('reference r', 'measured position y', 'Location', 'southoutside', 'Orientation', 'horizontal');
title('(a) r and y: the 1 Hz part and the first two sweeps');
subplot(2,1,2);
pcolor(Tsp, Fsp(2:end), PdB(2:end,:)); shading flat; set(gca, 'YScale', 'log');
% below ~20 Hz this window cannot resolve anything (the 1 Hz sine is visible in (a))
ylim([20 S.fs/2]); xlabel('time [s]'); ylabel('frequency [Hz]');
clim([max(PdB(:))-60 max(PdB(:))]); cb = colorbar; cb.Label.String = 'power of r [dB]';
title('(b) spectrogram of r: a 1 Hz sine, then repeated logarithmic sweeps');
saveFig(fig, 'q12_overview');

%% Step 4 - describe the sweep quantitatively
% Ridge = the frequency with most power in every spectrogram column.
[~, iMax] = max(PdB(2:end,:), [], 1);
fRidge = Fsp(iMax + 1);
% A sweep restarts where the ridge frequency suddenly drops a lot.
drops  = find(fRidge(1:end-1) > 1500 & fRidge(2:end) < 200);
tStart = Tsp(drops + 1);
Tsw    = mean(diff(tStart));                  % sweep period
tFirst = tStart(1) - Tsw;                     % the first sweep has no drop before it
fprintf('\nSweep restarts detected at t = %s s\n', mat2str(round(tStart,2)));
fprintf('Sweep period = %.3f s, first sweep starts at t = %.2f s -> %d sweeps in the record\n', Tsw, tFirst, numel(tStart)+1);
% Fit log10(f) = a + b*t inside one sweep (only the clean 30 Hz-5 kHz part)
k  = Tsp > tStart(1) & Tsp < tStart(2) & fRidge' > 30 & fRidge' < 5000;
pf = polyfit(Tsp(k) - tStart(1), log10(fRidge(k)'), 1);
fprintf('Sweep rate = %.2f decades per second (logarithmic sweep)\n', pf(1));
fprintf('Extrapolated sweep start = %.1f Hz, end = %.0f Hz\n', 10^pf(2), 10^(pf(2) + pf(1)*mean(diff(tStart))));
% Amplitude / offset of r
fprintf('r amplitude = %.2f V around an offset of %.2f V (r stays between %.2f and %.2f V)\n', ...
        (max(r)-min(r))/2, (max(r)+min(r))/2, min(r), max(r));
i1Hz = t < tFirst;                     % the 1 Hz sine part
fprintf('First part (t < %.2f s): slow sine, frequency from zero crossings = %.2f Hz\n', ...
        tFirst, 1/(mean(diff(find(diff(r(i1Hz) > 0.5) == 1)))*S.Ts));

%% Step 5 - zoom into the 2nd sweep at four instantaneous frequencies
fLook  = [20 100 700 3000];            % [Hz]
tSweep = tStart(2);
fig = newFig(17, 15);
for q = 1:numel(fLook)
    tf0   = tSweep + log10(fLook(q)/10^pf(2))/pf(1);   % time where the sweep is at fLook
    span  = max(4/fLook(q), 0.004);                     % show ~4 periods
    idx   = t > tf0 - span/2 & t < tf0 + span/2;
    subplot(2,2,q);
    plot(1e3*(t(idx)-tf0), r(idx), 'Color', [0 0.45 0.74]); hold on;
    plot(1e3*(t(idx)-tf0), y(idx), 'Color', [0.85 0.33 0.10]);
    xlabel('time around this moment [ms]'); ylabel('[V]');
    title(sprintf('sweep at about %g Hz', fLook(q)));
    ylim([-1 2]);
    if q == 1, legend('r', 'y', 'Location', 'south', 'Orientation', 'horizontal'); end
    % amplitude ratio and time lag in this window (for the log)
    ampR = (max(r(idx))-min(r(idx)))/2;  ampY = (max(y(idx))-min(y(idx)))/2;
    [c, lags] = xcorr(y(idx)-mean(y(idx)), r(idx)-mean(r(idx)), round(0.5/fLook(q)/S.Ts), 'coeff');
    [~, im] = max(c);
    if fLook(q) <= 100   % a time lag is only unambiguous when it is less than half a period
        fprintf('Around %5g Hz: y/r amplitude = %.2f, y lags r by %.0f us (= %.0f deg)\n', ...
                fLook(q), ampY/ampR, lags(im)*S.Ts*1e6, lags(im)*S.Ts*fLook(q)*360);
    else
        fprintf('Around %5g Hz: y/r amplitude = %.2f\n', fLook(q), ampY/ampR);
    end
end
saveFig(fig, 'q12_sweep_zoom');

%% Step 6 - the 1 Hz part: hysteresis between u (actuator input) and y
% At 1 Hz all linear dynamics are negligible (the resonance is at ~700 Hz),
% so y versus u should be a straight line if the piezo were linear.
% A loop (different path up and down) means hysteresis.
% We low-pass filter at 30 Hz to remove the small ~700 Hz ripple that is present.
[b, a] = butter(4, 30/(S.fs/2));
uf = filtfilt(b, a, u);  yf = filtfilt(b, a, y);
seg = t > 0.25 & t < tFirst - 0.05;        % only the 1 Hz sine (skip filter start-up)
fig = newFig(12, 10);
plot(uf(seg), yf(seg), 'k'); hold on;
xlabel('actuator command u [V] (low-pass 30 Hz)'); ylabel('position y [V] (low-pass 30 Hz)');
title('1 Hz part: y against u shows a hysteresis loop');
% loop width: for the same y, how different is u on the way up and down?
du   = [0; diff(yf)];
up   = seg & du > 0;  dn = seg & du < 0;
yg   = linspace(prctile(yf(seg),10), prctile(yf(seg),90), 50);
uUp  = interp1Unique(yf(up), uf(up), yg);
uDn  = interp1Unique(yf(dn), uf(dn), yg);
width = max(abs(uUp - uDn));
span  = max(uf(seg)) - min(uf(seg));
plot(uUp, yg, 'b.', uDn, yg, 'r.');
legend('y(u)', 'rising branch', 'falling branch', 'Location', 'northwest');
saveFig(fig, 'q12_hysteresis');
fprintf('\nHysteresis at 1 Hz (2 V peak-to-peak reference): max loop width = %.3f V of u = %.1f %% of the u range used (%.2f V)\n', ...
        width, 100*width/span, span);
% static relation y = k*u + c from the filtered 1 Hz part
pp = polyfit(uf(seg), yf(seg), 1);
fprintf('Straight-line fit y = %.3f*u + %.3f  -> slope (static gain) %.3f, offset %.3f V\n', pp(1), pp(2), pp(1), pp(2));
fprintf('-> to reach y = min(r) = %.2f V the controller needs u = %.2f V (spec lower limit is -1 V)\n', ...
        min(r), (min(r)-pp(2))/pp(1));

% Ripple: even during the slow 1 Hz sine, e (= r - y) contains a fast oscillation.
eSeg = e(seg) - mean(e(seg));
[Pe, fe] = pwelch(eSeg, hann(8192), [], 8192, S.fs);
[~, iPk] = max(Pe(fe > 50));  fe50 = fe(fe > 50);
eLow = filtfilt(b, a, e);  eRip = e(seg) - eLow(seg);
fprintf('Ripple on e during the 1 Hz part: rms %.3f V, peak %.3f V, dominant frequency %.0f Hz\n', ...
        rms(eRip), max(abs(eRip)), fe50(iPk));
fprintf('  (a 1 Hz sine through the loop would give only |S(1 Hz)| x 1 V ~ 0.005 V of error)\n');

%% Step 7 - numbers for "what if the reference amplitude were 5x larger?"
fprintf('\n--- 5x larger reference ---\n');
fprintf('Fraction of samples with u < -1 V NOW: %.1f %% (min u = %.3f V)\n', 100*mean(u < -1), min(u));
uMid = (max(u)+min(u))/2;  uAmp = (max(u)-min(u))/2;
fprintf('u now spans %.2f..%.2f V. Scaling the swing by 5 (linear assumption): %.1f .. %.1f V\n', ...
        min(u), max(u), uMid - 5*uAmp, uMid + 5*uAmp);
fprintf('That is %.1f V peak-to-peak, while the allowed range -1..10 V is only 11 V wide.\n', 10*uAmp);
yAmp = (max(y)-min(y))/2;
fprintf('y now spans %.2f..%.2f V (peaks above r because |T| > 1 near 100 Hz). x5: %.1f V peak-to-peak.\n', ...
        min(y), max(y), 10*yAmp);
diary off;

%% ---- local helper ------------------------------------------------------
function yi = interp1Unique(x, v, xi)
    % interpolate v(x) at xi after sorting and averaging duplicate x values
    [xs, ~, g] = unique(round(x, 4));
    vs = accumarray(g, v, [], @mean);
    yi = interp1(xs, vs, xi, 'linear', NaN);
end
