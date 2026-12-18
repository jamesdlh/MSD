%% Question 2.2 - Compare (a) feedback only, (b) FB + FF, (c) FB + FF with time advance
% Feedback controller C1 in all three. Same reference: minimum-jerk 0 -> 10 um in 1 ms
% (a raw step through F would need ~650 V, see 2.1); for (a) also the raw step.
% Compared: step-response values, sensitivity functions, stability margins,
% disturbance rejection / noise attenuation, and the actuator limit.
clearvars; close all;
here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..', 'common'));
M = setup_msd2();  log = fopen(fullfile(here, 'q22_log.txt'), 'w');  pr = @(varargin) fprintf2(log, varargin{:});
tau = M.tau;  h = 10;  Tm = 1e-3;  t0 = 1e-3;  dt = 1e-6;  t = (0:dt:13e-3)';   % move starts at 1 ms, so r(t + tau) starts at rest too
Tcl = feedback(M.C1*M.P, 1);  PS = feedback(M.P, M.C1);  CS = feedback(M.C1, M.P);

%% 1. Simulations (exact delay: 220 steps of 1 us)
r  = mjref(t, h, Tm, t0);   rA = mjref(t + tau, h, Tm, t0);
fb = lsim(M.F, r, t);       fc = lsim(M.F, rA, t);
ya = lsim(Tcl, r, t);
yb = ya + lsim(PS, fb, t);
yc = ya + lsim(PS, fc, t);
rstep = h*(t >= t0);
ystep = lsim(Tcl, rstep, t);                              % (a) with a raw step at t0
% controller output u = f + C(r - y); its feedback part is CS*(r - P f), computed in one go
ua = lsim(CS, r, t);  ub = fb + lsim(CS, r, t) - lsim(CS*M.P, fb, t);  uc = fc + lsim(CS, r, t) - lsim(CS*M.P, fc, t);

names = {'(a) FB only, raw step', '(a) FB only', '(b) FB + FF', '(c) FB + FF + advance'};
Y = {ystep, ya, yb, yc};  U = {lsim(CS, rstep, t), ua, ub, uc};  Fm = [0 0 max(abs(fb)) max(abs(fc))];
pr('Step-response values (0 -> %g um; minimum-jerk %g ms unless raw step). Times from the start of the move.\n', h, Tm*1e3);
pr('%-24s rise 10-90%% [ms]  settle 2%% [ms]  overshoot [%%]  max|e| [um]  max|f| [V]  max|u| [V]\n', 'structure');
res = zeros(4, 4);
for k = 1:4
    si = stepinfo(Y{k}, t, h, 'SettlingTimeThreshold', 0.02, 'RiseTimeLimits', [0.1 0.9]);
    rk = r;  if k == 1, rk = rstep; end
    res(k,:) = [si.RiseTime*1e3, (si.SettlingTime - t0)*1e3, si.Overshoot, max(abs(rk - Y{k}))];
    pr('%-24s %10.3f %16.3f %14.2f %12.3f %10.2f %10.2f\n', names{k}, res(k,:), Fm(k), max(abs(U{k})));
end
si = stepinfo(r, t, h, 'RiseTimeLimits', [0.1 0.9]);
pr('(the reference itself has a 10-90%% rise time of %.3f ms)\n\n', si.RiseTime*1e3);

fig = newfig(17, 14);
c = {[.75 .75 .75], [.45 .45 .45], [.85 .33 .10], [0 .45 .74]};
subplot(2,1,1); plot(t*1e3, r, 'k:', 'LineWidth', 1.3); hold on;
for k = 1:4, plot(t*1e3, Y{k}, 'Color', c{k}, 'LineWidth', 1.3); end
grid on; xlim([0.5 5]); ylabel('y [\mum]'); title('Step responses with C_1 (exact 220 \mus delay)');
legend(['reference (min. jerk)', names], 'Location', 'southeast');
subplot(2,1,2);
for k = 2:4, plot(t*1e3, r - Y{k}, 'Color', c{k}, 'LineWidth', 1.3); hold on; end
grid on; xlim([0.5 5]); xlabel('time [ms]'); ylabel('e = r - y [\mum]'); legend(names(2:4), 'Location', 'northeast');
savefig2(fig, fullfile(here, 'q22_step.png'));

%% 2. Frequency responses: the loop functions and the reference-to-error function
f = logspace(0, log10(2e4), 3000)';  H = @(G) squeeze(freqresp(G, 2*pi*f));
L = H(M.C1*M.P);  S = 1./(1+L);  T = L.*S;  Pf = H(M.P);  Ff = H(M.F);
Era = S;                                  % r -> e, feedback only
Erb = S.*(1 - Pf.*Ff);                    % r -> e, FF without advance
Erc = S.*(1 - Pf.*Ff.*exp(1j*2*pi*f*tau));   % r -> e, FF with advance = S(1 - P0 F)
fig = newfig(17, 15);
subplot(2,1,1);
loglog(f, abs(S), 'Color', [0 .45 .74], 'LineWidth', 1.3); hold on;
loglog(f, abs(T), 'Color', [.85 .33 .10], 'LineWidth', 1.3);
loglog(f, abs(Pf.*S), 'Color', [.47 .67 .19], 'LineWidth', 1.3);
loglog(f, abs(H(M.C1).*S), 'Color', [.5 .5 .5], 'LineWidth', 1.3); grid on; xlim([1 2e4]);
ylabel('magnitude'); legend('S  (n \rightarrow y)', 'T', 'PS (d \rightarrow y) [\mum/V]', 'CS (n \rightarrow u) [V/\mum]', 'Location', 'southwest');
title('Loop functions: IDENTICAL for (a), (b) and (c) - they only depend on C_1 P');
subplot(2,1,2);
loglog(f, abs(Era), 'Color', [.45 .45 .45], 'LineWidth', 1.3); hold on;
loglog(f, abs(Erb), 'Color', [.85 .33 .10], 'LineWidth', 1.3);
loglog(f, abs(Erc), 'Color', [0 .45 .74], 'LineWidth', 1.3); grid on; xlim([1 2e4]); ylim([1e-4 3]);
xlabel('frequency [Hz]'); ylabel('|e/r|');
legend('(a) S', '(b) S(1 - PF)', '(c) S(1 - P_0F)', 'Location', 'southeast');
title('Reference \rightarrow tracking error: the only function feedforward changes');
savefig2(fig, fullfile(here, 'q22_sensitivities.png'));
pr('Reference -> error |e/r| at a few frequencies:\n   f [Hz]     (a) S     (b) S(1-PF)   (c) S(1-P0F)\n');
for fq = [10 50 100 200 500]
    [~, i] = min(abs(f - fq));  pr('  %6g   %9.5f   %9.5f   %9.5f\n', fq, abs(Era(i)), abs(Erb(i)), abs(Erc(i)));
end

%% 3. Stability margins
m = margins_msd2(M.C1, M.P);
pr('\nStability margins (same for a, b, c: the loop is C1*P in all three):\n');
pr('  GM %.2f dB, PM %.1f deg, MM %.2f dB (max|S| %.3f), crossover %.1f Hz\n', m.GM, m.PM, m.MM, m.Smax, m.fc);
pr('  closed-loop poles are those of 1 + C1 P; F sits outside the loop and is itself stable: poles of F %s\n', mat2str(round(pole(M.F)'), 4));

%% 4. Disturbance rejection and noise: Part 1 budget with feedforward
B = deb_budget(M, M.C1);
pr('\nPart 1 budget (r = 0, C1): measured error %.4f um RMS with or without FF.\n', B.rms_y_coh);
pr('  With r = 0 the feedforward output f = F r = 0, so it adds nothing to the d and n terms.\n');
fclose(log);

function fprintf2(fid, varargin)
    fprintf(varargin{:});  fprintf(fid, varargin{:});
end
