%% REVIEW of question 1.5 - what the plant tells you physically
% Lead: Gabriel.  Reviewer: Dirk.
%
% WHAT I CHECK
%   A. Double the mass:  resonance to 0.707x, high frequencies 6 dB lower, DC gain the same?
%   B. Halve R:          the corner frequency of the RC filter doubles, so less phase lag?
%   C. The claim that the phase below -180 deg is "a strong indicator" of the RC filter.
%
% HOW MY METHOD IS DIFFERENT
%   The report uses formulas. I build a mass-spring-damper and an RC filter and simulate them
%   in time: I let the mass ring freely and count the vibrations, and I push it with a sine.
%   For C, I measure the phase slope from one FFT of the full recording (no windows).
clear; close all; clc;

%% 1. Resonance and DC gain from the measurement
D  = load(findData('MSD2026_Signals_for_CLSysID.mat'));
fs = 1/30e-6;
[f, P] = fftRatio(D.r, D.u, D.y, fs, 2);        % P = y/u, averaged over bands of 2 Hz
K   = mean(abs(P(f > 5 & f < 50)));             % DC gain
b   = find(f > 600 & f < 850);  [~, i] = max(abs(P(b)));  f0 = f(b(i));   % resonance [Hz]
fprintf('Measured plant: DC gain %.3f (%.1f dB), resonance at %.0f Hz\n\n', K, 20*log10(K), f0);

%% 2. What-if A: more mass
% m*x'' + d*x' + k*x = k*K*v.  Mass scaled to 1. Spring k and damper d stay the same.
m = 1;  k = m*(2*pi*f0)^2;  d = 2*0.01*sqrt(k*m);     % 0.01 = assumed damping ratio
fprintf('A. More mass           ringing [Hz]   ratio   gain at 50 Hz   gain at 4000 Hz\n');
for mNew = [1 1.5 2]
    fr(mNew*2) = ringFrequency(mNew, d, k);           %#ok<SAGROW>
    g50(mNew*2)   = sineGain(mNew, d, k, K, 50);      %#ok<SAGROW>
    g4000(mNew*2) = sineGain(mNew, d, k, K, 4000);    %#ok<SAGROW>
    fprintf('   total mass x %.1f       %6.0f      %.3f     %+5.2f dB        %+5.2f dB\n', mNew, ...
        fr(mNew*2), fr(mNew*2)/fr(2), 20*log10(g50(mNew*2)/g50(2)), 20*log10(g4000(mNew*2)/g4000(2)));
end
fprintf(['   Report: ratio 0.707, -6 dB, DC gain unchanged (gains are relative to mass x 1).\n' ...
         '   x 1.5 = the PAYLOAD doubles, but it is only half of the total moving mass.\n\n']);

%% 3. What-if B: half the resistance
% RC*v' = vin - v.  We do not know the real corner frequency, so I try three values.
fprintf('B. Phase lag of the RC filter at the resonance (%.0f Hz)\n', f0);
for fRC = [500 2000 5000]
    fprintf('   corner %4d Hz: %5.1f deg   ->   with R/2: %5.1f deg\n', fRC, rcPhase(fRC, f0), rcPhase(2*fRC, f0));
end
fprintf('   Report: less phase lag after halving R.\n\n');

%% 4. Claim C: RC filter or time delay?
% A delay gives a phase that keeps falling in a straight line: phase = -360*f*tau.
% An RC filter can never give more than 90 deg of lag in total.
% I use two bands without large resonance peaks inside.
fprintf('C. Phase drop inside a band without resonance peaks\n');
bands = [1200 1850; 2650 4250];
for j = 1:2
    in   = f >= bands(j,1) & f <= bands(j,2);
    ph   = unwrap(angle(P(in))) * 180/pi;
    fit  = polyfit(f(in), ph, 1);
    drop = fit(1) * (bands(j,2) - bands(j,1));
    fc   = logspace(1, 5, 2000);                      % every possible RC corner
    best = max(atand(bands(j,2)./fc) - atand(bands(j,1)./fc));
    fprintf('   %d-%d Hz: measured %.0f deg, RC filter at most -%.0f deg, delay needed about %.0f us\n', ...
            bands(j,1), bands(j,2), drop, best, -fit(1)/360*1e6);
end
fprintf('   So an RC filter alone cannot explain this. There must also be a time delay.\n');
% Note: the delay is an estimate. Resonances just outside the bands also add some phase.

%% 5. Figure
figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 20 8]);
subplot(1,2,1);  hold on; grid on;
for mNew = [1 2], [~, t, x] = ringFrequency(mNew, d, k); plot(t*1e3, x, 'LineWidth', 1.3); end
xlim([0 10]); xlabel('time [ms]'); ylabel('position (scaled)');
legend('mass', '2 x mass'); title('Free ringing');
subplot(1,2,2);  in = f > 2650 & f < 4250;  ph = unwrap(angle(P(in)))*180/pi;  ff = f(in);
plot(ff, ph - ph(1), 'LineWidth', 1.3); hold on; grid on;
fc = sqrt(2650*4250);  plot(ff, -(atand(ff/fc) - atand(ff(1)/fc)), 'LineWidth', 1.3);
xlabel('frequency [Hz]'); ylabel('phase change [deg]');
legend('measured', 'largest possible RC effect', 'Location', 'southwest'); title('RC filter or delay?');
saveFigure('C_check_q15');

%% ---------- helper functions ----------
function [f, H] = fftRatio(r, in, out, fs, width)
% Transfer from "in" to "out" with ONE FFT of the full signal, averaged over bands.
% Multiplying with conj(R) keeps only the part that is caused by r (not the noise).
    r = r(:)-mean(r);  in = in(:)-mean(in);  out = out(:)-mean(out);
    N = numel(r);  R = fft(r);  nb = round(width/(fs/N));      % FFT points per band
    A = movmean(fft(out).*conj(R), nb);  B = movmean(fft(in).*conj(R), nb);
    idx = (1 + round(nb/2) : nb : floor(N/2))';                % one point per band
    f = (idx-1)*fs/N;  H = A(idx)./B(idx);
end
function [fr, t, x] = ringFrequency(m, d, k)
% Pull the mass 1 unit out of position, let go, and count the zero crossings.
    dt = 1e-6;  t = (0:dt:0.05)';  x = zeros(size(t));
    step = expm([0 1; -k/m -d/m]*dt);  z = [1; 0];             % z = [position; speed]
    for i = 1:numel(t), x(i) = z(1);  z = step*z; end
    c  = find(x(1:end-1) > 0 & x(2:end) <= 0);                 % downward zero crossings
    fr = (numel(c)-1) / (t(c(end)) - t(c(1)));
end
function g = sineGain(m, d, k, K, f)
% Push with a sine, wait until the start-up effect is gone, measure the amplitude.
    dt = 2e-6;  t = (0:dt:0.4)';  x = zeros(size(t));
    M = expm([0 1 0; -k/m -d/m k*K/m; 0 0 0]*dt);              % exact step, constant force
    z = [0; 0; 0];
    for i = 1:numel(t), z(3) = sin(2*pi*f*t(i));  x(i) = z(1);  z = M*z; end
    s = t > 0.3;  w = 2*pi*f*t(s);
    g = norm([sin(w) cos(w)] \ x(s));
end
function ph = rcPhase(fRC, f)
% Send a sine through the RC filter and measure the phase shift of the output.
    dt = 1e-6;  t = (0:dt:0.05)';  v = zeros(size(t));  a = exp(-2*pi*fRC*dt);
    vin = sin(2*pi*f*(t + dt/2));                              % input halfway the step
    for i = 2:numel(t), v(i) = a*v(i-1) + (1-a)*vin(i-1); end
    s = t > 0.03;  w = 2*pi*f*t(s);  c = [sin(w) cos(w)] \ v(s);
    ph = atan2d(c(2), c(1));
end
