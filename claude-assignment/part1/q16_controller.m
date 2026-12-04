%% Q1.6  What is inside the controller?
% -------------------------------------------------------------------------
% WHAT THIS SCRIPT DOES (step by step)
%   Step 1  Load the estimated controller C (Q1.4).
%   Step 2  Read the features straight from the data: slope and phase at low
%           frequency, the dip, the phase lead after the dip, the high-frequency
%           phase slope.
%   Step 3  Fit candidate structure 1 (only elements from the course):
%              C1 = ki/s * (1 + s/w_PI) * N(s) * exp(-s tau)       PI * notch * delay
%           N(s) = (s^2/wz^2 + 2 zz s/wz + 1) / (s^2/wp^2 + 2 zp s/wp + 1)
%   Step 4  Fit two other structures:
%              C2 = PI * notch * first-order LOW-PASS  (low-pass instead of delay)
%              C3 = I  * notch * delay                  (no proportional part)
%           If two structures fit (almost) equally well, the frequency response
%           alone cannot tell them apart.
%   Step 5  Measured loop L = PC = T/S: cross-over, phase margin, modulus margin.
%   Step 6  Figure.
% OUTPUT
%   figures/q16_controller.png, results/q16_log.txt, results/controller_fit.mat
% -------------------------------------------------------------------------
clearvars; close all;
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))), 'common'));
P = msdPaths();
logFile = fullfile(P.results, 'q16_log.txt'); if exist(logFile,'file'), delete(logFile); end
diary(logFile); diary on;
fprintf('==== Q1.6  What is inside the controller ====\n');

%% Step 1 - load
E  = load(fullfile(P.results, 'plant_controller.mat'));
f  = E.f;  Cd = E.C;  s = 1j*2*pi*f;
ok = E.okC & f >= 2 & f <= 9000;

%% Step 2 - features straight from the data
mag = 20*log10(abs(Cd));  ph = angle(Cd)*180/pi;
at  = @(fq) find(f >= fq, 1);
fprintf('Low frequency: |C| slope 2->20 Hz = %.1f dB/decade, phase at 2/5/10 Hz = %.1f / %.1f / %.1f deg\n', ...
        mag(at(20)) - mag(at(2)), ph(at(2)), ph(at(5)), ph(at(10)));
fprintf('  -> integrator: an ideal I-action gives -20 dB/decade and -90 deg\n');
fprintf('Phase at 100 Hz = %.1f deg (extra lag below the dip)\n', ph(at(100)));
band = f > 400 & f < 1500;
[mn, im] = min(mag(band)); fb = f(band);
fprintf('Deepest dip: %.1f dB at %.0f Hz (plant resonance was at ~716 Hz)\n', mn, fb(im));
fprintf('Phase after the dip: %.1f deg at 1.5 kHz (phase LEAD), |C| rises %.1f dB from 1 to 4 kHz\n', ...
        ph(at(1500)), mag(at(4000)) - mag(at(1000)));
hf = f >= 6000 & f <= 9000;
pp = polyfit(f(hf), unwrap(angle(Cd(hf))), 1);
fprintf('High-frequency phase slope 6-9 kHz -> %.0f us of delay (one sample = 30 us)\n', -pp(1)/(2*pi)*1e6);

%% Step 3 + 4 - fit three candidate structures
fo  = f(ok);  so = s(ok);  Co = Cd(ok);          % only the trusted bins are used in the fit
w   = 1 ./ fo;                                   % every decade counts the same
N   = @(fz, zz, fp, zp, s) (s.^2/(2*pi*fz)^2 + 2*zz*s/(2*pi*fz) + 1) ./ (s.^2/(2*pi*fp)^2 + 2*zp*s/(2*pi*fp) + 1);
% parameter vector p = [ki, f_PI, fz, zz, fp, zp, x]   (all > 0, optimised as logs)
%   x = delay [us] for C1 and C3, x = low-pass corner [Hz] for C2
C1 = @(p, s) p(1)./s .* (1 + s/(2*pi*p(2))) .* N(p(3), p(4), p(5), p(6), s) .* exp(-s*p(7)*1e-6);
C2 = @(p, s) p(1)./s .* (1 + s/(2*pi*p(2))) .* N(p(3), p(4), p(5), p(6), s) ./ (1 + s/(2*pi*p(7)));
C3 = @(p, s) p(1)./s .*                          N(p(3), p(4), p(5), p(6), s) .* exp(-s*p(7)*1e-6);
models = {C1, C2, C3};
names  = {'C1: PI * notch * delay', 'C2: PI * notch * low-pass', 'C3: I * notch * delay'};
extra  = {'tau [us]', 'f_LP [Hz]', 'tau [us]'};
x0     = {30, 6000, 30};
opts   = optimset('MaxFunEvals', 6e4, 'MaxIter', 6e4, 'TolX', 1e-10, 'TolFun', 1e-12);
pfit = cell(1,3);  J = inf(1,3);
for m = 1:3
    cst = @(q) sum(w .* abs(log(models{m}(exp(q), so) ./ Co)).^2);
    for st = [1 2 3]                                  % a few different starting points
        z0 = {[1500 190 770 0.1 800 5 x0{m}], [1000 100 730 0.05 730 1 x0{m}], [1500 300 750 0.1 2000 0.7 x0{m}]};
        q  = fminsearch(cst, log(z0{st}), opts);
        q  = fminsearch(cst, q, opts);
        if cst(q) < J(m) && all(isfinite(exp(q))) && max(exp(q)) < 1e6, J(m) = cst(q); pfit{m} = exp(q); end
    end
end
pfit{3}(2) = NaN;                                  % C3 has no PI zero (parameter not used)
fprintf('\n%-28s %8s %8s %8s %7s %8s %7s %10s %8s\n', 'structure', 'ki', 'f_PI', 'fz[Hz]', 'zz', 'fp[Hz]', 'zp', 'extra', 'J/J(C1)');
for m = 1:3
    p = pfit{m};
    fprintf('%-28s %8.0f %8.1f %8.1f %7.3f %8.0f %7.2f %10.1f %8.2f   (extra = %s)\n', names{m}, p, J(m)/J(1), extra{m});
end
p1 = pfit{1};
relErr = abs(C1(p1, so) ./ Co - 1);
fprintf('C1: median |C_fit/C_data - 1| = %.1f %%, 90th percentile %.1f %%\n', 100*median(relErr), 100*prctile(relErr, 90));
if p1(6) > 1
    rp = p1(5) * (p1(6) + [-1 1]*sqrt(p1(6)^2 - 1));
    fprintf('C1 notch denominator has zeta > 1 -> two REAL poles at %.0f Hz and %.0f Hz (a wide notch)\n', rp);
end
fprintf('C1: proportional gain above the PI zero kp = ki/w_PI = %.2f (%.1f dB)\n', p1(1)/(2*pi*p1(2)), 20*log10(p1(1)/(2*pi*p1(2))));

%% Step 5 - the measured loop L = T/S = PC
L  = E.L;  fL = f;  okL = E.cohT > 0.8 & E.cohS > 0.8;
ic = find(abs(L(1:end-1)) >= 1 & abs(L(2:end)) < 1 & fL(1:end-1) < 600, 1, 'first');
pm = 180 + angle(L(ic))*180/pi;
Sx = abs(1./(1 + L));  Sx(~(fL > 1 & fL < 9000)) = 0;
[Smax, iS] = max(Sx);
fprintf('\nMeasured loop L = T/S:\n');
fprintf('   cross-over (|L| = 1) at %.0f Hz, phase margin %.1f deg (coherence there T %.2f, S %.2f)\n', ...
        fL(ic), pm, E.cohT(ic), E.cohS(ic));
fprintf('   max|S| = %.2f dB at %.0f Hz  -> modulus margin 1/max|S| = %.2f\n', 20*log10(Smax), fL(iS), 1/Smax);
% phase cross-over(s) of L, only where T and S are trustworthy (coherence > 0.8, f < 4.3 kHz)
sel = okL & fL > 1 & fL < 4300;
fLb = fL(sel);  Lb = L(sel);
phL = unwrap(angle(Lb))*180/pi;
k   = floor((phL + 180)/360);
ip  = find(diff(k) ~= 0 & diff(fLb) < 3);        % crossing between two neighbouring trusted bins
gm  = -20*log10(abs(Lb(ip)));
[gmMin, j] = min(gm);
fprintf('   phase passes -180 deg (mod 360) at %s Hz\n', mat2str(round(fLb(ip))'));
fprintf('   smallest gain margin in the trusted band: %.1f dB at %.0f Hz\n', gmMin, fLb(ip(j)));
fprintf('   (in 600-900 Hz the coherence is too low to read a reliable margin; there |L| peaks at %.1f dB)\n', ...
        20*log10(max(abs(L(fL > 600 & fL < 900)))));

%% Step 6 - figure
Cf1 = C1(p1, s);  Cf2 = C2(pfit{2}, s);  Cf3 = C3(pfit{3}, s);
fig = newFig(17, 13);
subplot(2,1,1);
md = mag; md(~ok) = NaN;  mb = mag; mb(ok) = NaN;
semilogx(f, md, 'Color', [0.45 0.45 0.45]); hold on;
semilogx(f, mb, 'Color', [0.85 0.85 0.85]);
semilogx(f, 20*log10(abs(Cf1)), 'k', 'LineWidth', 1.4);
semilogx(f, 20*log10(abs(Cf2)), '--', 'Color', [0.85 0.33 0.10]);
semilogx(f, 20*log10(abs(Cf3)), ':', 'Color', [0 0.45 0.74], 'LineWidth', 1.4);
xlim([1 9000]); ylim([-45 50]); ylabel('|C| [dB]');
legend('estimated C (coherence > 0.8)', 'estimated C (coherence < 0.8)', 'C1: PI \cdot notch \cdot delay', ...
       'C2: PI \cdot notch \cdot low-pass', 'C3: I \cdot notch \cdot delay', 'Location', 'southwest');
title(sprintf('C1: k_i = %.0f, f_{PI} = %.0f Hz, notch %.0f Hz (\\zeta_z = %.2f, \\zeta_p = %.1f), \\tau = %.0f \\mus', ...
      p1(1), p1(2), p1(3), p1(4), p1(6), p1(7)), 'FontSize', 10);
subplot(2,1,2);
pd = ph; pd(~ok) = NaN;  pb = ph; pb(ok) = NaN;
semilogx(f, pd, '.', 'Color', [0.45 0.45 0.45], 'MarkerSize', 3); hold on;
semilogx(f, pb, '.', 'Color', [0.85 0.85 0.85], 'MarkerSize', 3);
semilogx(f, angle(Cf1)*180/pi, 'k', 'LineWidth', 1.4);
semilogx(f, angle(Cf2)*180/pi, '--', 'Color', [0.85 0.33 0.10]);
semilogx(f, angle(Cf3)*180/pi, ':', 'Color', [0 0.45 0.74], 'LineWidth', 1.4);
xlim([1 9000]); ylim([-180 90]); yticks(-180:45:90); xlabel('frequency [Hz]'); ylabel('phase [deg]');
saveFig(fig, 'q16_controller');

cfit.p1 = p1; cfit.p2 = pfit{2}; cfit.p3 = pfit{3}; cfit.J = J; %#ok<STRNU>
save(fullfile(P.results, 'controller_fit.mat'), '-struct', 'cfit');
diary off;
