%% Q2.5  Practical limits and the final design
% -------------------------------------------------------------------------
% REQUIREMENTS
%   (1) reference between 0 and 10 V
%   (2) feedforward signal |f| <= 30 V
%   (3) |transfer function n -> y| < 1.5 at ALL frequencies
%   + still GM >= 6 dB, PM >= 30 deg, max|S| <= 6 dB
%
% THE NOISE CONDITION AS A FREQUENCY RESPONSE
%   In Figure 2, n is added to the plant output and y is taken AFTER that sum
%   (y is what the sensor gives and what is fed back). Then
%        y = T r + P S d + S n      ->   n -> y  =  S = 1/(1+CP)
%   so (3) means   |S(jw)| < 1.5 for all w   <=>   max|S| < 3.52 dB
%   <=> the Nyquist curve stays OUTSIDE a circle of radius 1/1.5 = 0.67 around -1.
%   This is stricter than the modulus-margin requirement (max|S| <= 6 dB).
%   Other reading: if y meant the TRUE position (before n is added), then
%   n -> y = -T and the condition is |T(jw)| < 1.5. We make the final design
%   satisfy BOTH readings.
%   The feedforward F does not change S or T (Q2.4), so this is a pure feedback check.
%
% WHAT THIS SCRIPT DOES (step by step)
%   Step 1  Load plant, the Q2.2 controller and the Q2.4 feedforward.
%   Step 2  Check the noise condition for the Q2.2 design.
%   Step 3  Redesign: same controller structure, search again with the
%           extra limits max|S| <= 3.4 dB and max|T| <= 3.4 dB (small margin below 3.52).
%           Also print the noise gain to the actuator max|CS| and cap fp.
%   Step 4  Re-check ALL margins of the new design on a fine grid.
%   Step 5  Feedforward limit: reference = 0 -> 10 V minimum-jerk move in 1 ms.
%           Compute f = F r and its maximum. Also: other move times and a raw step.
%   Step 6  Final simulation (final C + F): y, e, f. Step-response numbers.
%   Step 7  Summary table: Q2.2 design vs final design.
% OUTPUT
%   figures/q25_noise.png, figures/q25_feedforward.png, figures/q25_final_time.png
%   results/C_final.mat, results/q25_log.txt
% -------------------------------------------------------------------------
clearvars; close all;
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))), 'common'));
P = msdPaths();
logFile = fullfile(P.results, 'q25_log.txt'); if exist(logFile,'file'), delete(logFile); end
diary(logFile); diary on;
fprintf('==== Q2.5  Practical limits and final design ====\n');

%% Step 1 - load
G   = loadPlant();  s = tf('s');
D22 = load(fullfile(P.results, 'C_22.mat'));  C22 = D22.C22;
DF  = load(fullfile(P.results, 'F_24.mat'));  F = DF.F;
fF  = logspace(0, log10(2e4), 40000);
fS  = logspace(0, log10(2e4), 8000);
limdB = 20*log10(1.5);
fprintf('Noise limit 1.5 = %.2f dB\n', limdB);

%% Step 2 - noise check of the Q2.2 design
m22 = loopMetrics(C22, G, fF);
fprintf('\nQ2.2 design: max|S| = %.2f dB at %.0f Hz -> |n->y| max = %.2f  (limit 1.5): %s\n', ...
        m22.MM, m22.fMM, 10^(m22.MM/20), passFail(m22.MM < limdB));
fprintf('             max|T| = %.2f dB at %.0f Hz -> %.2f (other reading, limit 1.5): %s\n', ...
        m22.Tpk, m22.fTpk, 10^(m22.Tpk/20), passFail(m22.Tpk < limdB));

%% Step 3 - redesign with the noise limit
% For every candidate we also print the high-frequency NOISE GAIN to the
% actuator: u = -C S n, so max|CS| above 1 kHz says how much of the (flat)
% sensor noise ends up in u. A skewed notch with a high pole frequency fp
% gives more bandwidth but also more of this noise gain ((fp/490)^2).
req = struct('GM', 6, 'PM', 30, 'MM', 3.4, 'Tpk', 3.4);
N2  = notchFilter(2144, 0.02, 2144, 0.3);
fpList = [1000 1500 2000 2500 3000 3500 4000 5000];
cands  = [];
hf = fF > 1000;
CS22 = abs(squeeze(freqresp(C22, 2*pi*fF(:)))) .* abs(m22.S);
fprintf('Q2.2 design: max|CS| above 1 kHz = %.1f dB\n', 20*log10(max(CS22(hf))));
fprintf('%8s %8s %8s %8s %18s\n', 'fp [Hz]', 'zeta_p', 'k', 'fc [Hz]', 'max|CS|>1kHz [dB]');
for fp = fpList
    for zp = [0.3 0.5 0.7]
        Cs = notchFilter(490, 0.1, fp, zp) * N2 / s;
        [k, m] = maxGain(Cs, G, req, fS);
        CSf = abs(squeeze(freqresp(k*Cs, 2*pi*fF(:)))) .* abs(1./(1 + squeeze(freqresp(k*Cs*G, 2*pi*fF(:)))));
        cands(end+1,:) = [fp zp k m.fc 20*log10(max(CSf(hf)))]; %#ok<SAGROW>
        fprintf('%8d %8.1f %8.0f %8.1f %18.1f\n', cands(end,:));
    end
end
% Choice: the bandwidth keeps creeping up with fp, but slowly, while the
% noise gain grows fast. We cap the skewed-notch pole at fp = 3 kHz.
fpCap = 3000;
ok = cands(:,1) <= fpCap;
[~, i] = max(cands(:,4) .* ok);
best = struct('fp', cands(i,1), 'zp', cands(i,2), 'k', cands(i,3), 'fc', cands(i,4));
[~, j] = max(cands(:,4));
fprintf('Best of all: fp = %d Hz -> fc = %.1f Hz, noise gain %.1f dB\n', cands(j,1), cands(j,4), cands(j,5));
fprintf('Chosen (fp <= %d Hz): fp = %d Hz -> fc = %.1f Hz, noise gain %.1f dB\n', fpCap, best.fp, best.fc, cands(i,5));
fprintf('   -> giving up %.0f %% bandwidth saves %.1f dB of high-frequency noise gain\n', ...
        100*(1 - cands(i,4)/cands(j,4)), cands(j,5) - cands(i,5));
kFin = floor(best.k/10)*10;
Cfin = kFin * notchFilter(490, 0.1, best.fp, best.zp) * N2 / s;

%% Step 4 - re-check everything on the fine grid
mF = loopMetrics(Cfin, G, fF);
fprintf('\nFINAL controller: C(s) = %g/s * N1(s) * N2(s)\n', kFin);
fprintf('   N1: skewed notch, zeros 490 Hz (zeta 0.1), poles %d Hz (zeta %.1f)\n', best.fp, best.zp);
fprintf('   N2: notch, zeros 2144 Hz (zeta 0.02), poles 2144 Hz (zeta 0.3)\n');
fprintf('   fc = %.1f Hz, PM = %.1f deg, GM = %.1f dB, max|S| = %.2f dB (|S| <= %.2f), max|T| = %.2f dB, stable %d\n', ...
        mF.fc, mF.PM, mF.GM, mF.MM, 10^(mF.MM/20), mF.Tpk, mF.stable);
fprintf('   checks: GM >= 6 %s | PM >= 30 %s | max|S| <= 6 dB %s | |S| < 1.5 %s | |T| < 1.5 %s | one cross-over %s\n', ...
        passFail(mF.GM >= 6), passFail(mF.PM >= 30), passFail(mF.MM <= 6), passFail(mF.MM < limdB), ...
        passFail(mF.Tpk < limdB), passFail(numel(mF.fcAll) == 1));
am = allmargin(pade(Cfin*G, 10));
fprintf('   cross-check allmargin (Pade 10): GM %.1f dB, PM %.1f deg\n', ...
        20*log10(min(am.GainMargin(am.GainMargin > 0))), min(am.PhaseMargin));
fprintf('   price of the noise limit: bandwidth %.0f -> %.0f Hz (%.0f %% lower)\n', m22.fc, mF.fc, 100*(1 - mF.fc/m22.fc));
% robustness of the final design to a +-5 % resonance shift (for information)
for sc = [0.95 1.05]
    [z0, p0, k0] = zpkdata(G, 'v');  idx = abs(abs(p0)/(2*pi) - 490) < 1;  p1 = p0;  p1(idx) = p0(idx)*sc;
    mR = loopMetrics(Cfin, zpk(z0, p1, k0*sc^2, 'InputDelay', totaldelay(G)), fF);
    fprintf('   resonance at %.0f Hz: PM %.1f, GM %.1f dB, max|S| %.2f dB, stable %d\n', 490*sc, mR.PM, mR.GM, mR.MM, mR.stable);
end
save(fullfile(P.results, 'C_final.mat'), 'Cfin', 'kFin', 'best', 'mF');

% Figure: noise condition
th = linspace(0, 2*pi, 400);
fig = newFig(17, 17);
subplot(2,1,1);
semilogx(fF, 20*log10(abs(m22.S)), '--', 'Color', [0.6 0.6 0.6], 'LineWidth', 1.2); hold on;
semilogx(fF, 20*log10(abs(mF.S)), 'Color', [0 0.45 0.74], 'LineWidth', 1.4);
semilogx(fF, 20*log10(abs(mF.T)), 'Color', [0.85 0.33 0.10], 'LineWidth', 1.4);
yline(limdB, 'r-', '1.5 = 3.52 dB'); yline(6, 'k:', '6 dB (MM)');
xlim([1 2e4]); ylim([-40 10]); xlabel('frequency [Hz]'); ylabel('magnitude [dB]');
legend('|S| = |n \rightarrow y|, Q2.2 design', '|S| = |n \rightarrow y|, final design', '|T|, final design', ...
       'Location', 'southwest', 'FontSize', 9);
title('Noise requirement |n \rightarrow y| < 1.5');
subplot(2,1,2);
plot(real(m22.L), imag(m22.L), '--', 'Color', [0.6 0.6 0.6]); hold on;
plot(real(mF.L), imag(mF.L), 'Color', [0 0.45 0.74], 'LineWidth', 1.4);
plot(-1 + cos(th)/1.5, sin(th)/1.5, 'r-');
plot(-1 + 0.5*cos(th), 0.5*sin(th), 'k:');
plot(-1, 0, 'r+', 'MarkerSize', 12, 'LineWidth', 2);
axis equal; xlim([-2 0.5]); ylim([-1.5 0.6]); xlabel('Re L'); ylabel('Im L');
legend('Q2.2 design', 'final design', '|S| = 1.5 circle (radius 0.67)', 'MM circle (radius 0.5)', '-1', ...
       'Location', 'eastoutside', 'FontSize', 9);
saveFig(fig, 'q25_noise');

%% Step 5 - feedforward limit
% Reference used for the check: hold 0 V for 1 ms, then a minimum-jerk move
% from 0 to 10 V that takes Tmove = 1 ms, then hold 10 V. (10 V = full range.)
Tmove = 1e-3;  dt = 0.25e-6;
[t, r] = minJerkRef(Tmove, 10, 1e-3, 10e-3, dt);
fsig = lsim(F, r, t);
[fMax, iMax] = max(abs(fsig));
fprintf('\nFeedforward check: 0 -> 10 V minimum-jerk move in %.1f ms\n', Tmove*1e3);
fprintf('   max |f| = %.2f V at t = %.3f ms (limit 30 V): %s\n', fMax, t(iMax)*1e3, passFail(fMax <= 30));
fprintf('   static part 10 V / K0 = %.2f V; the rest comes from accelerating the 490 Hz mass-spring mode\n', 10*dcgain(F));
fprintf('   Other move times (same F):\n');
TmList = [0.25 0.4 0.5 0.75 1 2 5]*1e-3;
fMaxList = zeros(size(TmList));
for i = 1:numel(TmList)
    [ti, ri] = minJerkRef(TmList(i), 10, 0.5e-3, 0.5e-3 + TmList(i) + 3e-3, dt);
    fMaxList(i) = max(abs(lsim(F, ri, ti)));
    fprintf('      Tmove = %5.2f ms -> max |f| = %6.2f V %s\n', TmList(i)*1e3, fMaxList(i), passFail(fMaxList(i) <= 30));
end
tStep = (0:dt:3e-3)';  rStep = 10*(tStep >= 0.5e-3);
fStep = lsim(F, rStep, tStep);
fprintf('   A raw 10 V STEP would give max |f| = %.0f V (F has gain (fLP/f0)^2/K0 = %.1f at high frequency)\n', ...
        max(abs(fStep)), (DF.fLP/490)^2/dcgain(F)*dcgain(F)^2);

fig = newFig(17, 11);
yyaxis left;
plot(t*1e3, r, 'k', 'LineWidth', 1.2); ylabel('reference r [V]'); ylim([-2 35]);
yyaxis right;
plot(t*1e3, fsig, 'LineWidth', 1.4); hold on; yline(30, 'r--', '30 V limit');
plot(t(iMax)*1e3, fsig(iMax), 'o');
ylabel('feedforward f [V]'); ylim([-2 35]);
xlabel('time [ms]');
title(sprintf('0 \\rightarrow 10 V in %.0f ms (minimum jerk): max |f| = %.1f V', Tmove*1e3, fMax));
saveFig(fig, 'q25_feedforward');

%% Step 6 - final simulation: final feedback + feedforward
Ta  = feedback(Cfin*G, 1);
PS  = feedback(G, Cfin);
ya  = lsim(Ta, r, t);
yb  = ya + lsim(PS, fsig, t);
eb  = r - yb;
tau  = totaldelay(G);
rAdv = interp1(t, r, t + tau, 'linear', r(end));   % preview: F gets r 220 us early
fAdv = lsim(F, rAdv, t);
yp   = ya + lsim(PS, fAdv, t);
fprintf('\nFinal design, same 1 ms move:\n');
fprintf('   feedback only       : max |e| = %.3f V, max y = %.2f V\n', max(abs(r - ya)), max(ya));
fprintf('   feedback + FF       : max |e| = %.3f V, max y = %.2f V (overshoot %.0f %%)\n', max(abs(eb)), max(yb), 10*(max(yb) - 10));
fprintf('   FB + FF with preview: max |e| = %.3f V, max y = %.2f V, max |f| = %.2f V\n', max(abs(r - yp)), max(yp), max(abs(fAdv)));
for thr = [0.1 0.02]
    fprintf('   |e| stays below %.2f V (%.1f %% of 10 V) from t = %.2f ms on (move ends at %.2f ms)\n', ...
            thr, thr*10, t(find(abs(eb) > thr, 1, 'last'))*1e3, (1e-3 + Tmove)*1e3);
end
tS  = (0:0.2e-6:12e-3)';
siF = stepinfo(step(Ta, tS), tS, 1, 'SettlingTimeThreshold', 0.02);
S22 = load(fullfile(P.results, 'step_22.mat'));
fprintf('   unit step (feedback only): rise %.0f us, overshoot %.1f %%, settling %.2f ms\n', ...
        siF.RiseTime*1e6, siF.Overshoot, siF.SettlingTime*1e3);
fig = newFig(17, 13);
subplot(2,1,1);
plot(t*1e3, r, 'k:', t*1e3, ya, 'Color', [0.6 0.6 0.6]); hold on;
plot(t*1e3, yb, 'Color', [0 0.45 0.74], 'LineWidth', 1.3);
plot(t*1e3, yp, '--', 'Color', [0.47 0.67 0.19], 'LineWidth', 1.3);
xlim([0 6]);
ylabel('[V]'); legend('r', 'y, feedback only', 'y, feedback + feedforward', 'y, FB + FF with 220 \mus preview', 'Location', 'southeast');
title('Final design: 0 \rightarrow 10 V in 1 ms');
subplot(2,1,2);
plot(t*1e3, r - ya, 'Color', [0.6 0.6 0.6]); hold on;
plot(t*1e3, eb, 'Color', [0 0.45 0.74], 'LineWidth', 1.3);
plot(t*1e3, r - yp, '--', 'Color', [0.47 0.67 0.19], 'LineWidth', 1.3);
xlim([0 6]);
xlabel('time [ms]'); ylabel('e = r - y [V]'); legend('feedback only', 'feedback + feedforward', 'FB + FF with preview', 'Location', 'northeast');
saveFig(fig, 'q25_final_time');

%% Step 7 - summary
fprintf('\n%-28s %14s %14s\n', '', 'Q2.2 design', 'final design');
fprintf('%-28s %14.0f %14.0f\n', 'integrator gain k', D22.kF, kFin);
fprintf('%-28s %14d %14d\n', 'skewed-notch poles [Hz]', D22.fp, best.fp);
fprintf('%-28s %14.1f %14.1f\n', 'bandwidth fc [Hz]', m22.fc, mF.fc);
fprintf('%-28s %14.1f %14.1f\n', 'PM [deg]', m22.PM, mF.PM);
fprintf('%-28s %14.1f %14.1f\n', 'GM [dB]', m22.GM, mF.GM);
fprintf('%-28s %14.2f %14.2f\n', 'max|S| = max|n->y| [dB]', m22.MM, mF.MM);
fprintf('%-28s %14.2f %14.2f\n', 'max|T| [dB]', m22.Tpk, mF.Tpk);
fprintf('%-28s %14.0f %14.0f\n', 'step rise time [us]', S22.si.RiseTime*1e6, siF.RiseTime*1e6);
fprintf('%-28s %14.1f %14.1f\n', 'step overshoot [%]', S22.si.Overshoot, siF.Overshoot);
fprintf('%-28s %14.2f %14.2f\n', 'step settling 2% [ms]', S22.si.SettlingTime*1e3, siF.SettlingTime*1e3);
fprintf('%-28s %14s %14.1f\n', 'max |f|, 1 ms move [V]', 'same F', fMax);
diary off;

function out = passFail(c)
    if c, out = 'PASS'; else, out = 'FAIL'; end
end
