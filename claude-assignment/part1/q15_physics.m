%% Q1.5  What the plant tells you physically, and two "what if" questions
% -------------------------------------------------------------------------
% WHAT THIS SCRIPT DOES (step by step)
%   Step 1  Load the estimated plant P (Q1.4).
%   Step 2  List the features automatically: DC gain, resonance peaks,
%           anti-resonance dips, low-frequency phase.
%   Step 3  Measure the time delay from the HIGH-frequency phase slope.
%           (Far above all poles a delay is the only thing that keeps
%            lowering the phase linearly with frequency: phase = -360 f tau.)
%   Step 4  Fit a SIMPLE PHYSICAL MODEL to the trusted low-frequency part
%           (2 - 900 Hz):
%             P_model(s) = K * w0^2/(s^2 + 2 z w0 s + w0^2)   <- flexure spring + moving mass
%                            * 1/(1 + s/(2 pi f_RC))           <- amplifier R + piezo C (first-order lag)
%                            * exp(-s tau)                     <- sampling, filters, electronics
%                            * exp(-j phi_h)                   <- hysteresis (constant phase lag)
%           All parameters free. Then compare the model with the
%           high-frequency phase it did NOT see (step 3).
%   Step 5  Show what the data can NOT separate: refit with f_RC fixed at
%           several values.
%   Step 6  What-if (i): payload mass doubled.  w0 = sqrt(k/m), damping c fixed.
%   Step 7  What-if (ii): amplifier resistance R halved -> RC corner doubles.
%           Two scenarios, because step 4/5 show the lag is ambiguous.
%   Step 8  Figures.
% OUTPUT
%   figures/q15_model_fit.png, figures/q15_whatif.png
%   results/q15_log.txt, results/plant_model.mat
% -------------------------------------------------------------------------
clearvars; close all;
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))), 'common'));
P = msdPaths();
logFile = fullfile(P.results, 'q15_log.txt'); if exist(logFile,'file'), delete(logFile); end
diary(logFile); diary on;
fprintf('==== Q1.5  Physical interpretation of the estimated plant ====\n');

%% Step 1 - load
E = load(fullfile(P.results, 'plant_controller.mat'));
f = E.f;  Pd = E.P;  coh = E.cohT .* E.cohCS;  s = 1j*2*pi*f;

%% Step 2 - features
lowF = f >= 2 & f <= 20;
fprintf('DC gain (2-20 Hz): |P| = %.3f (%.2f dB)\n', mean(abs(Pd(lowF))), 20*log10(mean(abs(Pd(lowF)))));
fprintf('Phase at 2, 5, 10, 20 Hz: %s deg\n', mat2str(round(angle(Pd(ismember(round(f), [2 5 10 20])))*180/pi, 1)'));
fprintf('  (a 250 us delay would give only %.1f, %.1f, %.1f, %.1f deg)\n', -360*[2 5 10 20]*250e-6);
mag  = 20*log10(abs(Pd));
band = f > 300 & f < 5000;
magS = movmean(mag, 5);                     % light smoothing against single-bin noise
[pk, locP] = findpeaks(magS(band),  'MinPeakProminence', 6);
[~,  locD] = findpeaks(-magS(band), 'MinPeakProminence', 6);
fb = f(band);
fprintf('Resonance peaks (prominence > 6 dB):      %s Hz\n', mat2str(round(fb(locP))'));
fprintf('   their heights:                           %s dB\n', mat2str(round(pk'*10)/10));
fprintf('Anti-resonance dips (prominence > 6 dB):  %s Hz\n', mat2str(round(fb(locD))'));
i300 = find(f >= 300, 1);
fprintf('|P| at 300 Hz relative to DC: %+.2f dB (one undamped 720 Hz mode alone would give %+.2f dB)\n', ...
        mag(i300) - 20*log10(mean(abs(Pd(lowF)))), -20*log10(1 - (300/720)^2));

%% Step 3 - delay from the high-frequency phase slope
hf = f >= 2650 & f <= 4250 & E.okP;               % trusted band above the 2-2.6 kHz modes
pp = polyfit(f(hf), unwrap(angle(Pd(hf))), 1);
tauHF = -pp(1)/(2*pi);
hf2 = f >= 1200 & f <= 1850 & E.okP;              % second trusted band, as a check
pp2 = polyfit(f(hf2), unwrap(angle(Pd(hf2))), 1);
fprintf('\nDelay from phase slope: %.0f us (2.65-4.25 kHz), %.0f us (1.2-1.85 kHz)\n', ...
        tauHF*1e6, -pp2(1)/(2*pi)*1e6);
fprintf('  (these slopes still contain a bit of phase from nearby modes, so they are upper values)\n');

%% Step 4 - fit the physical model on 2 - 900 Hz
fitBand = f >= 2 & f <= 900;                % stop before the extra dip/peak pair at ~960/1005 Hz
w = coh ./ (1 - coh + 0.02);                % trust weight (high coherence -> high weight)
w = w ./ f;                                 % 1/f: every decade counts the same (bins are linear in f)
w(~fitBand) = 0;
model = @(p, s) p(1) * (2*pi*p(2))^2 ./ (s.^2 + 2*p(3)*(2*pi*p(2))*s + (2*pi*p(2))^2) ...
                 ./ (1 + s/(2*pi*p(4))) .* exp(-s*p(5)) .* exp(-1j*p(6)*pi/180);
cost  = @(p) sum(w .* abs(log(model(p, s) ./ Pd)).^2);
% Optimiser variables: K, f0, zeta, fRC as log (keeps them positive),
% tau in microseconds (|q5|), phi_h in degrees.
fromQ = @(q) [exp(q(1:4)), abs(q(5))*1e-6, q(6)];
toQ   = @(p) [log(p(1:4)), p(5)*1e6, p(6)];
opts  = optimset('MaxFunEvals', 4e4, 'MaxIter', 4e4, 'TolX', 1e-10, 'TolFun', 1e-12);
p0    = [0.7, 720, 0.02, 3000, 150e-6, 5];      % K, f0, zeta, fRC, tau, phi_h

best = Inf;
for fRCstart = [500 2000 10000]                 % several starts -> avoid a local minimum
    q = fminsearch(@(q) cost(fromQ(q)), toQ([p0(1:3) fRCstart p0(5:6)]), opts);
    q = fminsearch(@(q) cost(fromQ(q)), q, opts);
    if cost(fromQ(q)) < best, best = cost(fromQ(q)); pf = fromQ(q); end
end
p2 = pf;                                        % (name used in step 5)
fprintf('\nBest fit on 2-900 Hz:\n');
fprintf('   K = %.3f   f0 = %.1f Hz   zeta = %.4f   f_RC = %.0f Hz   tau = %.0f us   phi_h = %.1f deg\n', ...
        pf(1), pf(2), pf(3), pf(4), pf(5)*1e6, pf(6));
fprintf('   half-power bandwidth of the resonance 2*zeta*f0 = %.1f Hz\n', 2*pf(3)*pf(2));
relErr = abs(model(pf, s) ./ Pd - 1);
fprintf('   median |P_model/P_data - 1| in 2-550 Hz = %.1f %%\n', 100*median(relErr(f >= 2 & f <= 550)));
% Test the model on the trusted HIGH-frequency phase (which it did not see):
% compare the phase change between 1.2 kHz and 4.25 kHz.
hfAll = (f >= 1200 & f <= 1850 | f >= 2650 & f <= 4250) & E.okP;
iA = find(hfAll, 1, 'first');  iB = find(hfAll, 1, 'last');
dData = unwrap(angle(Pd(iA:iB)));  dMod = unwrap(angle(model(pf, s(iA:iB))));
fprintf('   phase change from %.0f to %.0f Hz: data %.0f deg, model %.0f deg\n', f(iA), f(iB), ...
        (dData(end)-dData(1))*180/pi, (dMod(end)-dMod(1))*180/pi);
fprintf('   -> the model misses a delay of about %.0f us that is clearly present at high frequency\n', ...
        -((dData(end)-dData(1)) - (dMod(end)-dMod(1)))/(2*pi*(f(iB)-f(iA)))*1e6);

%% Step 5 - what can the data NOT separate?  f_RC fixed, tau free
fprintf('\nRefit with f_RC FIXED and tau free (2-900 Hz):\n');
fprintf('%10s %10s %10s %10s %10s %12s\n', 'fRC [Hz]', 'tau [us]', 'f0 [Hz]', 'zeta', 'phi_h', 'J / J(best)');
for fr = [500 1000 2000 5000 1e6]
    pick = @(qq) fromQ([qq(1:3) log(fr) qq(4:5)]);
    q0   = toQ([p0(1:3) fr p0(5:6)]);
    qq   = fminsearch(@(qq) cost(pick(qq)), q0([1:3 5 6]), opts);
    qq   = fminsearch(@(qq) cost(pick(qq)), qq, opts);
    pp   = pick(qq);
    fprintf('%10.0f %10.0f %10.1f %10.4f %10.1f %12.2f\n', fr, pp(5)*1e6, pp(2), pp(3), pp(6), cost(pp)/cost(p2));
end
fprintf('(1e6 Hz = no RC pole at all.)\n');

%% Step 6 + 7 - what-if predictions (with the fitted model)
% (i) payload mass doubled.  w0 = sqrt(k/m); damping coefficient c = 2 zeta sqrt(k m) unchanged.
%     beta = payload share of the moving mass (m_payload = beta*m, unknown!).
%     Adding one more payload: m_new = m (1 + beta).
%     beta = 0.5 : payload is half of the moving mass   -> w0 / sqrt(1.5)
%     beta = 1   : payload dominates (upper bound)       -> w0 / sqrt(2)
betas = [0.5 1.0];
P_i   = cell(size(betas));
for a = 1:numel(betas)
    sc = sqrt(1 + betas(a));
    pm = pf;  pm(2) = pf(2)/sc;  pm(3) = pf(3)/sc;
    P_i{a} = model(pm, s);
    fprintf('\n(i) payload doubled, beta = %.1f: f0 %.0f -> %.0f Hz, zeta %.4f -> %.4f, peak +%.1f dB, DC gain unchanged\n', ...
            betas(a), pf(2), pm(2), pf(3), pm(3), 20*log10(sc));
end
% (ii) amplifier R halved -> RC time constant halves -> corner frequency doubles
%     Scenario a: the ~540 Hz lag of the fit IS the amplifier-R / piezo-C pole.
%     Scenario b: the lag is mostly delay (electronics); the RC pole is far
%                 above the measured band (we take 5 kHz as an example).
pr = pf;  pr(4) = 2*pf(4);
P_ii = model(pr, s);
fprintf('\n(ii) R halved, scenario a: RC corner %.0f -> %.0f Hz.\n', pf(4), pr(4));
for fq = [100 300 500 1000 3000]
    [~, k] = min(abs(f - fq));
    fprintf('    at %4.0f Hz: phase %+.1f deg, magnitude %+.2f dB\n', fq, ...
        angle(P_ii(k)/model(pf, s(k)))*180/pi, 20*log10(abs(P_ii(k)/model(pf, s(k)))));
end
fb5 = 5000;
fprintf('(ii) R halved, scenario b: RC corner %.0f -> %.0f Hz: at 1 kHz %+.1f deg, %+.2f dB (hardly visible)\n', fb5, 2*fb5, ...
        (atan(1000/fb5) - atan(1000/(2*fb5)))*180/pi, 20*log10(abs((1+1j*1000/fb5)/(1+1j*1000/(2*fb5)))));

%% Step 8 - figures
Pm1 = model(pf, s);
wrap = @(x) mod(x*180/pi + 360, -360);           % show phase between -360 and 0 deg
fig = newFig(17, 14);
subplot(2,1,1);
semilogx(f, mag, 'Color', [0.6 0.6 0.6]); hold on;
semilogx(f, 20*log10(abs(Pm1)), 'k', 'LineWidth', 1.5);
xline(900, 'k:', 'fit band ends');
xlim([1 9000]); ylim([-50 30]); ylabel('|P| [dB]');
legend('estimated plant (Q1.4)', 'physical model (fitted on 2-900 Hz)', 'Location', 'southwest');
title(sprintf('Model: K = %.2f, f_0 = %.0f Hz, \\zeta = %.4f, f_{RC} = %.0f Hz, \\tau = %.0f \\mus, \\phi_h = %.1f\\circ', ...
      pf(1), pf(2), pf(3), pf(4), pf(5)*1e6, pf(6)));
subplot(2,1,2);
phD = wrap(angle(Pd));  phDbad = phD;  phD(~E.okP) = NaN;  phDbad(E.okP) = NaN;
semilogx(f, phD, '.', 'Color', [0.45 0.45 0.45], 'MarkerSize', 3); hold on;
semilogx(f, phDbad, '.', 'Color', [0.85 0.85 0.85], 'MarkerSize', 3);
semilogx(f, wrap(angle(Pm1)), 'k.', 'MarkerSize', 4);
xlim([1 9000]); ylim([-360 0]); yticks(-360:90:0); xlabel('frequency [Hz]'); ylabel('phase [deg] (wrapped)');
legend('data, coherence > 0.8', 'data, coherence < 0.8', 'model', 'Location', 'southwest');
saveFig(fig, 'q15_model_fit');

fig = newFig(17, 13);
fp = f >= 1 & f <= 5000;
subplot(2,1,1);
semilogx(f(fp), 20*log10(abs(Pm1(fp))), 'k', 'LineWidth', 1.5); hold on;
semilogx(f(fp), 20*log10(abs(P_i{1}(fp))), '--', 'Color', [0.85 0.33 0.10]);
semilogx(f(fp), 20*log10(abs(P_i{2}(fp))), '-',  'Color', [0.85 0.33 0.10]);
semilogx(f(fp), 20*log10(abs(P_ii(fp))), '-',  'Color', [0 0.45 0.74]);
xlim([10 5000]); ylim([-50 35]); ylabel('|P| [dB]');
legend('model of the measured plant', '(i) 2x payload, payload = half of moving mass', ...
       '(i) 2x payload, payload dominates', '(ii) R halved (if the 540 Hz lag is the RC pole)', 'Location', 'southwest');
title('Predicted change of the frequency response');
subplot(2,1,2);
semilogx(f(fp), unwrap(angle(Pm1(fp)))*180/pi, 'k', 'LineWidth', 1.5); hold on;
semilogx(f(fp), unwrap(angle(P_i{1}(fp)))*180/pi, '--', 'Color', [0.85 0.33 0.10]);
semilogx(f(fp), unwrap(angle(P_i{2}(fp)))*180/pi, '-',  'Color', [0.85 0.33 0.10]);
semilogx(f(fp), unwrap(angle(P_ii(fp)))*180/pi, '-', 'Color', [0 0.45 0.74]);
xlim([10 5000]); ylim([-720 30]); xlabel('frequency [Hz]'); ylabel('phase [deg]');
saveFig(fig, 'q15_whatif');

pmodel.p = pf; pmodel.tauHF = tauHF;
pmodel.names = {'K','f0','zeta','fRC','tau','phi_h'}; %#ok<STRNU>
save(fullfile(P.results, 'plant_model.mat'), '-struct', 'pmodel');
diary off;
