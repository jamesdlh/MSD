%% Q2.3  What it means in the time domain
% -------------------------------------------------------------------------
% WHAT THIS SCRIPT DOES (step by step)
%   Step 1  Load the plant and the Q2.2 controller.
%   Step 2  Closed loop T = CP/(1+CP) with MATLAB's feedback(C*P, 1).
%           The 220 us delay stays EXACT: MATLAB keeps it as an "internal
%           delay" in a state-space model, so no Pade approximation is needed.
%   Step 3  Unit step response and stepinfo:
%             rise time      = time from 10 % to 90 % of the final value
%             overshoot      = (peak - final)/final * 100 %
%             settling time  = time after which y stays within 2 % of final
%   Step 4  Cross-check: the same with a 10th-order Pade approximation of the delay.
%   Step 5  Relate the numbers to bandwidth and margins (rules of thumb).
% OUTPUT
%   figures/q23_step.png, results/q23_log.txt
% -------------------------------------------------------------------------
clearvars; close all;
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))), 'common'));
P = msdPaths();
logFile = fullfile(P.results, 'q23_log.txt'); if exist(logFile,'file'), delete(logFile); end
diary(logFile); diary on;
fprintf('==== Q2.3  Step response of the Q2.2 design ====\n');

%% Step 1 - load
G = loadPlant();
D = load(fullfile(P.results, 'C_22.mat'));  C = D.C22;  m = D.m;

%% Step 2 - closed loop with the exact delay
T = feedback(C*G, 1);                         % unity negative feedback
fprintf('Closed loop has internal delay(s): %s s\n', mat2str(T.InternalDelay', 3));

%% Step 3 - step response + stepinfo
t  = (0:0.2e-6:12e-3)';                       % 0.2 us steps, 12 ms
y  = step(T, t);
si = stepinfo(y, t, 1, 'SettlingTimeThreshold', 0.02, 'RiseTimeLimits', [0.1 0.9]);
fprintf('Exact delay:  rise time %.0f us, overshoot %.1f %%, settling time (2 %%) %.2f ms, peak %.3f at %.0f us\n', ...
        si.RiseTime*1e6, si.Overshoot, si.SettlingTime*1e3, si.Peak, si.PeakTime*1e6);

%% Step 4 - cross-check with Pade
Tp  = feedback(pade(C*G, 10), 1);
yp  = step(Tp, t);
sip = stepinfo(yp, t, 1, 'SettlingTimeThreshold', 0.02, 'RiseTimeLimits', [0.1 0.9]);
fprintf('Pade(10):     rise time %.0f us, overshoot %.1f %%, settling time (2 %%) %.2f ms\n', ...
        sip.RiseTime*1e6, sip.Overshoot, sip.SettlingTime*1e3);
fprintf('Max difference between both step responses: %.2e\n', max(abs(y - yp)));

%% Step 5 - relate to bandwidth and margins
fprintf('\nRules of thumb (second-order like loop):\n');
fprintf('   rise time ~ 0.35 / f_bw(-3 dB of T) = 0.35/%.0f Hz = %.0f us   (measured %.0f us)\n', ...
        m.fbw, 0.35/m.fbw*1e6, si.RiseTime*1e6);
fprintf('   rise time ~ 1.8/(2 pi fc)          = %.0f us\n', 1.8/(2*pi*m.fc)*1e6);
fprintf('   PM %.1f deg -> overshoot for a 2nd-order loop ~ %.0f %% (zeta ~ PM/100 = %.2f)\n', ...
        m.PM, 100*exp(-pi*(m.PM/100)/sqrt(1-(m.PM/100)^2)), m.PM/100);
fprintf('   |T| peak %.2f dB\n', m.Tpk);
% where does the slow tail come from? closed-loop poles near the integrator region
Tpd = pade(T, 10);  [wn, zt] = damp(Tpd);
[~, k] = min(wn);
fprintf('   slowest closed-loop pole: %.0f Hz (zeta %.2f) -> time constant %.2f ms\n', wn(k)/(2*pi), zt(k), 1/(wn(k)*zt(k))*1e3);
% error after 1, 2, 5 ms
for tt = [0.5 1 2 5]*1e-3
    [~, i] = min(abs(t - tt));
    fprintf('   error 1 - y at %.1f ms = %.4f\n', tt*1e3, 1 - y(i));
end

%% Figure
fig = newFig(17, 10);
plot(t*1e3, y, 'k', 'LineWidth', 1.4); hold on;
plot(t*1e3, yp, '--', 'Color', [0.85 0.33 0.10]);
yline(1, 'k:');  yline([0.98 1.02], ':', 'Color', [0.5 0.5 0.5]);
xline(si.SettlingTime*1e3, 'b:', sprintf('settled %.2f ms', si.SettlingTime*1e3));
xlabel('time [ms]'); ylabel('y [-] (unit step on r)'); xlim([0 t(end)*1e3]);
legend('exact delay', 'Pade(10) delay', 'Location', 'northeast');
title(sprintf('Step response: rise %.0f \\mus, overshoot %.1f %%, settling (2%%) %.2f ms', ...
      si.RiseTime*1e6, si.Overshoot, si.SettlingTime*1e3));
axes('Position', [0.55 0.22 0.33 0.33]);         % zoom on the first 1.5 ms
plot(t*1e3, y, 'k', t*1e3, yp, '--'); xlim([0 1.5]); grid on; title('first 1.5 ms', 'FontSize', 9);
saveFig(fig, 'q23_step');

save(fullfile(P.results, 'step_22.mat'), 'si', 't', 'y');
diary off;
