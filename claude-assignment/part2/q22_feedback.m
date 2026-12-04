%% Q2.2  Design the feedback controller for maximum bandwidth
% -------------------------------------------------------------------------
% REQUIREMENTS   GM >= 6 dB,  PM >= 30 deg,  modulus margin: max|S| <= 6 dB
% DEFINITIONS
%   bandwidth      = cross-over frequency fc where |L(j 2 pi fc)| = 1, L = C*P
%                    (we also report where |T| drops below -3 dB)
%   modulus margin = shortest distance from the Nyquist curve L(jw) to -1
%                  = 1 / max_w |S(jw)|,   S = 1/(1+L)
%                    "MM <= 6 dB" means max|S| <= 6 dB (= 2), i.e. distance >= 0.5
%   Everything is computed from the exact frequency response (exact delay).
%
% WHAT THIS SCRIPT DOES (step by step)
%   Step 1  Load the plant.
%   Step 2  Design A: integrator only, C = k/s.  Find the largest k that meets
%           every requirement (helper maxGain: bisection on k).
%   Step 3  Design B: add a NOTCH at 490 Hz (zeros on the plant resonance).
%   Step 4  Design C: make it a SKEWED notch (poles at a higher frequency fp)
%           and sweep fp and its damping.
%   Step 5  Design D: as C plus a second notch at the 2144 Hz mode; sweep again.
%   Step 6  Upper bound: what could ANY controller reach if only the delay
%           were left (integrator + pure delay)?
%   Step 7  Final controller: margins, Bode, Nyquist, S and T.
%   Step 8  Robustness: what if the 490 Hz resonance shifts by +-5 %?
%   Step 9  Made-up Nyquist curve that meets GM and PM but fails the MM.
% OUTPUT
%   figures/q22_*.png, results/C_22.mat, results/q22_log.txt
% -------------------------------------------------------------------------
clearvars; close all;
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))), 'common'));
P = msdPaths();
logFile = fullfile(P.results, 'q22_log.txt'); if exist(logFile,'file'), delete(logFile); end
diary(logFile); diary on;
fprintf('==== Q2.2  Feedback design for maximum bandwidth ====\n');

%% Step 1 - plant and requirements
G   = loadPlant();
s   = tf('s');
req = struct('GM', 6, 'PM', 30, 'MM', 6);
fS  = logspace(0, log10(2e4), 8000);         % grid for the searches
fF  = logspace(0, log10(2e4), 40000);        % fine grid for the final numbers
report = @(name, k, m) fprintf('%-46s k = %8.1f  fc = %6.1f Hz  PM = %5.1f  GM = %5.1f dB  max|S| = %5.2f dB  -3dB(T) = %5.0f Hz\n', ...
                               name, k, m.fc, m.PM, m.GM, m.MM, m.fbw);

%% Step 2 - Design A: integrator only
[kA, mA] = maxGain(1/s, G, req, fS);
report('A: integrator', kA, mA);

%% Step 3 - Design B: integrator + ordinary notch at 490 Hz
% zeros exactly on the plant resonance (490 Hz, zeta 0.1); poles at the same
% frequency with more damping. Try a few pole dampings.
bestB = struct('fc', 0);
for zp = [0.3 0.5 0.7 1.0]
    C = notchFilter(490, 0.1, 490, zp) / s;
    [k, m] = maxGain(C, G, req, fS);
    report(sprintf('B: integrator + notch (zeta_p = %.1f)', zp), k, m);
    if m.fc > bestB.fc, bestB = struct('fc', m.fc, 'zp', zp, 'k', k); end
end

%% Step 4 - Design C: integrator + SKEWED notch, sweep fp and zeta_p
fpList = [490 600 700 800 1000 1200 1500 2000 2500 3000];
zpList = [0.3 0.5 0.7];
fcC = zeros(numel(zpList), numel(fpList));
for i = 1:numel(zpList)
    for j = 1:numel(fpList)
        C = notchFilter(490, 0.1, fpList(j), zpList(i)) / s;
        [~, m] = maxGain(C, G, req, fS);
        fcC(i,j) = m.fc * (m.fc > 0);
    end
end
[vC, iC] = max(fcC(:));  [iz, ip] = ind2sub(size(fcC), iC);
fprintf('C: best skewed notch: fp = %d Hz, zeta_p = %.1f -> fc = %.1f Hz\n', fpList(ip), zpList(iz), vC);

%% Step 5 - Design D: skewed notch + notch on the 2144 Hz mode
N2 = notchFilter(2144, 0.02, 2144, 0.3);     % zeros on the 2144 Hz plant poles
fcD = zeros(numel(zpList), numel(fpList));
for i = 1:numel(zpList)
    for j = 1:numel(fpList)
        C = notchFilter(490, 0.1, fpList(j), zpList(i)) * N2 / s;
        [~, m] = maxGain(C, G, req, fS);
        fcD(i,j) = m.fc;
    end
end
[vD, iD] = max(fcD(:));  [izD, ipD] = ind2sub(size(fcD), iD);
fprintf('D: best skewed notch + 2nd notch: fp = %d Hz, zeta_p = %.1f -> fc = %.1f Hz\n', fpList(ipD), zpList(izD), vD);

%% Step 6 - upper bound set by the delay alone
Gdelay = zpk([], [], dcgain(G), 'InputDelay', totaldelay(G));     % only gain + delay
[kU, mU] = maxGain(1/s, Gdelay, req, fS);
report('Upper bound: integrator + pure 220 us delay', kU, mU);
Grc = zpk(-2*pi*1000, [-2*pi*1378 -2*pi*4000], 1, 'InputDelay', totaldelay(G));
Grc = Grc * dcgain(G) / dcgain(Grc);
[kU2, mU2] = maxGain(1/s, Grc, req, fS);
report('Upper bound: + 1000 Hz zero, 1378/4000 Hz poles', kU2, mU2);

%% Step 7 - the final controller (Design D, best point of the sweep)
fp = fpList(ipD);  zp = zpList(izD);
Cshape = notchFilter(490, 0.1, fp, zp) * N2 / s;
[kF, ~] = maxGain(Cshape, G, req, fS);
kF  = floor(kF/10)*10;                       % round DOWN to a clean number (keeps a little margin)
C22 = kF * Cshape;
m   = loopMetrics(C22, G, fF);
fprintf('\nFINAL controller (Q2.2):\n');
fprintf('   C(s) = %g/s * N1(s) * N2(s)\n', kF);
fprintf('   N1: skewed notch, zeros 490 Hz (zeta 0.1), poles %d Hz (zeta %.1f)\n', fp, zp);
fprintf('   N2: notch, zeros 2144 Hz (zeta 0.02), poles 2144 Hz (zeta 0.3)\n');
report('   final', kF, m);
fprintf('   modulus margin (distance to -1) = %.3f  (>= 0.5 required), max|S| at %.0f Hz\n', m.minDist, m.fMM);
fprintf('   phase cross-over at %.0f Hz; closed loop stable: %d; |T| peak %.2f dB\n', m.fpc, m.stable, m.Tpk);
fprintf('   high-frequency gain of the skewed notch: (fp/fz)^2 = %.1f (%.1f dB)\n', (fp/490)^2, 40*log10(fp/490));
am = allmargin(pade(C22*G, 10));
fprintf('   cross-check with allmargin (Pade 10): smallest GM %.1f dB, PM %.1f deg\n', ...
        20*log10(min(am.GainMargin(am.GainMargin > 0))), min(am.PhaseMargin));
save(fullfile(P.results, 'C_22.mat'), 'C22', 'kF', 'fp', 'zp', 'm');

% ---- Figure: design steps (evidence that the bandwidth is pushed) ----
fig = newFig(17, 13);
semilogx(fpList, fcC', '--o'); hold on;  set(gca, 'ColorOrderIndex', 1);
semilogx(fpList, fcD', '-s', 'LineWidth', 1.4);
yline(mA.fc, 'k:', sprintf('A: integrator %.0f Hz', mA.fc), 'LabelHorizontalAlignment', 'left');
yline(bestB.fc, 'k-.', sprintf('B: + notch %.0f Hz', bestB.fc), 'LabelHorizontalAlignment', 'left');
yline(mU.fc, 'r:', sprintf('bound: delay only %.0f Hz', mU.fc), 'LabelHorizontalAlignment', 'left');
yline(mU2.fc, 'r-.', sprintf('bound: delay + RC pole/zero %.0f Hz', mU2.fc), 'LabelHorizontalAlignment', 'left', 'LabelVerticalAlignment', 'bottom');
xlabel('pole frequency f_p of the skewed notch [Hz]'); ylabel('highest cross-over f_c [Hz]');
legend([compose('C: \\zeta_p = %.1f', zpList'); compose('D: \\zeta_p = %.1f (+ notch 2144 Hz)', zpList')], ...
       'Location', 'southoutside', 'NumColumns', 2, 'FontSize', 9);
ylim([0 1.15*mU.fc]); xlim([450 3200]);
title('Highest bandwidth that still meets GM, PM and MM');
saveFig(fig, 'q22_design_steps');

% ---- Figure: open-loop Bode with margins ----
w  = 2*pi*fF;
Lf = m.L;  Cf = squeeze(freqresp(C22, w));  Gf = squeeze(freqresp(G, w));
fig = newFig(17, 15);
subplot(2,1,1);
semilogx(fF, 20*log10(abs(Gf)), 'Color', [0.6 0.6 0.6]); hold on;
semilogx(fF, 20*log10(abs(Cf)), '--', 'Color', [0 0.45 0.74]);
semilogx(fF, 20*log10(abs(Lf)), 'k', 'LineWidth', 1.4);
yline(0, 'k:'); xline(m.fc, 'r:', sprintf('f_c = %.0f Hz', m.fc));
xlim([1 2e4]); ylim([-80 60]); ylabel('magnitude [dB]');
legend('plant P', 'controller C', 'open loop L = CP', 'Location', 'southwest');
title(sprintf('Open loop: f_c = %.0f Hz, PM = %.1f\\circ, GM = %.1f dB, max|S| = %.2f dB', m.fc, m.PM, m.GM, m.MM));
subplot(2,1,2);
semilogx(fF, unwrap(angle(Lf))*180/pi, 'k', 'LineWidth', 1.4); hold on;
yline(-180, 'r:'); xline(m.fc, 'r:'); xline(m.fpc, 'b:', sprintf('-180\\circ at %.0f Hz', m.fpc));
xlim([1 2e4]); ylim([-900 0]); yticks(-900:90:0);
xlabel('frequency [Hz]'); ylabel('phase of L [deg]');
saveFig(fig, 'q22_bode');

% ---- Figure: Nyquist ----
fig = newFig(15, 14);
th = linspace(0, 2*pi, 400);
plot(real(Lf), imag(Lf), 'k', 'LineWidth', 1.4); hold on;
plot(real(Lf), -imag(Lf), ':', 'Color', [0.6 0.6 0.6]);
plot(cos(th), sin(th), 'Color', [0 0.45 0.74]);                        % unit circle (PM)
plot(-1 + 0.5*cos(th), 0.5*sin(th), 'r--');                           % MM limit circle
plot(-1, 0, 'r+', 'MarkerSize', 12, 'LineWidth', 2);
[~, iMM] = max(abs(m.S));
plot([-1 real(Lf(iMM))], [0 imag(Lf(iMM))], 'r-', 'LineWidth', 1.2);
plot(-1/10^(m.GM/20), 0, 'bs', 'MarkerFaceColor', 'b');
ic = find(abs(Lf) < 1, 1);  plot([0 real(Lf(ic))], [0 imag(Lf(ic))], 'b-');
axis equal; xlim([-2.2 1.2]); ylim([-2.2 1.2]);
xlabel('Re L'); ylabel('Im L');
legend('L(j\omega), \omega > 0', 'L(j\omega), \omega < 0', 'unit circle', 'distance 0.5 around -1 (MM limit)', ...
       '-1', sprintf('closest distance %.2f', m.minDist), sprintf('GM point (%.1f dB)', m.GM), ...
       sprintf('PM line (%.0f\\circ)', m.PM), 'Location', 'southeast', 'FontSize', 9);
title('Nyquist plot of the final loop (zoom around -1)');
saveFig(fig, 'q22_nyquist');

% ---- Figure: S and T ----
fig = newFig(17, 9);
semilogx(fF, 20*log10(abs(m.S)), 'Color', [0 0.45 0.74], 'LineWidth', 1.3); hold on;
semilogx(fF, 20*log10(abs(m.T)), 'Color', [0.85 0.33 0.10], 'LineWidth', 1.3);
yline(6, 'r--', 'max|S| limit 6 dB');  yline(20*log10(1.5), 'm:', '1.5 (3.5 dB), see Q2.5');
xlim([1 2e4]); ylim([-60 12]); xlabel('frequency [Hz]'); ylabel('magnitude [dB]');
legend('S = 1/(1+L)', 'T = L/(1+L)', 'Location', 'southwest');
title('Sensitivity and complementary sensitivity of the Q2.2 design');
saveFig(fig, 'q22_sensitivity');

%% Step 8 - robustness of the notch to a shifted resonance (explains the main trade-off)
shifted = @(sc) shiftResonance(G, 490, sc);
fprintf('\nRobustness check (final C, plant resonance changed, damping kept):\n');
for scale = [0.95 1.05]
    m2 = loopMetrics(C22, shifted(scale), fF);
    fprintf('   resonance at %.0f Hz: fc %.0f Hz, PM %.1f, GM %.1f dB, max|S| %.2f dB, stable %d\n', ...
            490*scale, m2.fc, m2.PM, m2.GM, m2.MM, m2.stable);
end
% Robust variant: the requirements must hold for the nominal plant AND for
% the resonance at -5 % and +5 %. A wider notch (more damping in the zeros)
% helps; search it together with the pole frequency and damping.
Grob = {G, shifted(0.95), shifted(1.05)};
best = struct('fc', 0);
for zz = [0.1 0.2 0.3 0.5]
    for fpR = [1000 1500 2000 2500]
        for zpR = [0.3 0.5 0.7]
            Cs = notchFilter(490, zz, fpR, zpR) * N2 / s;
            [kR, mR] = maxGain(Cs, Grob, req, fS);
            if mR.fc > best.fc, best = struct('fc', mR.fc, 'k', kR, 'zz', zz, 'fp', fpR, 'zp', zpR, 'm', mR); end
        end
    end
end
fprintf('Robust variant (meets GM/PM/MM for resonance at 466, 490 and 514 Hz):\n');
fprintf('   notch zeros 490 Hz zeta %.1f, poles %d Hz zeta %.1f, k = %.0f -> nominal fc = %.0f Hz (PM %.1f, GM %.1f dB, max|S| %.2f dB)\n', ...
        best.zz, best.fp, best.zp, best.k, best.m.fc, best.m.PM, best.m.GM, best.m.MM);
fprintf('   -> robustness to a 5 %% resonance shift costs %.0f Hz of bandwidth (%.0f %%)\n', m.fc - best.m.fc, 100*(1 - best.m.fc/m.fc));
robust = best; save(fullfile(P.results, 'C_22_robust.mat'), 'robust');

%% Step 9 - made-up Nyquist curve: GM and PM fine, modulus margin NOT
% A smooth curve through hand-chosen points (this is a sketch, not a real system).
pts = [ 0.05-4.0j;  -0.25-1.6j;  -0.62-0.78j;  -0.74-0.32j;  -0.52-0.08j;  -0.38+0.05j;  -0.18+0.10j;  0];
tt  = linspace(0, 1, numel(pts));  tq = linspace(0, 1, 600);
Lm  = interp1(tt, real(pts), tq, 'pchip') + 1j*interp1(tt, imag(pts), tq, 'pchip');
[dmin, im] = min(abs(Lm + 1));
iu  = find(abs(Lm) < 1, 1);  pmFake = 180 + angle(Lm(iu))*180/pi;
ir  = find(imag(Lm(1:end-1)) < 0 & imag(Lm(2:end)) >= 0, 1);  gmFake = -20*log10(abs(real(Lm(ir))));
fprintf('\nMade-up Nyquist curve: PM = %.0f deg, GM = %.1f dB, but distance to -1 = %.2f -> max|S| = %.1f dB (> 6 dB)\n', ...
        pmFake, gmFake, dmin, -20*log10(dmin));
fig = newFig(13, 12);
plot(real(Lm), imag(Lm), 'k', 'LineWidth', 1.6); hold on;
plot(cos(th), sin(th), 'Color', [0 0.45 0.74]);
plot(-1 + 0.5*cos(th), 0.5*sin(th), 'r--');
plot(-1, 0, 'r+', 'MarkerSize', 12, 'LineWidth', 2);
plot([-1 real(Lm(im))], [0 imag(Lm(im))], 'r-', 'LineWidth', 1.5);
plot(real(Lm(ir)), 0, 'bs', 'MarkerFaceColor', 'b');
plot([0 real(Lm(iu))], [0 imag(Lm(iu))], 'b-');
axis equal; xlim([-1.8 0.6]); ylim([-1.6 0.6]);
xlabel('Re L'); ylabel('Im L');
legend('made-up L(j\omega)', 'unit circle', 'MM limit (distance 0.5)', '-1', ...
       sprintf('distance %.2f < 0.5', dmin), sprintf('GM = %.1f dB', gmFake), sprintf('PM = %.0f\\circ', pmFake), ...
       'Location', 'southeast', 'FontSize', 9);
title('GM and PM met, modulus margin violated');
saveFig(fig, 'q22_madeup_nyquist');
diary off;

%% ---- local helper ------------------------------------------------------
function G2 = shiftResonance(G, fr, scale)
    % move the complex pole pair near fr [Hz] by the factor scale (same damping, same DC gain)
    [z0, p0, k0] = zpkdata(G, 'v');
    idx = abs(abs(p0)/(2*pi) - fr) < 1;
    p1  = p0;  p1(idx) = p0(idx) * scale;
    G2  = zpk(z0, p1, k0 * scale^2, 'InputDelay', totaldelay(G));
end
