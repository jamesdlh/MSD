%% REVIEW of question 1.6 - what is inside the controller
% Lead: Gabriel.  Reviewer: Dirk.
%
% WHAT I CHECK
%   A. Integrator: slope -20 dB/decade and phase -90 deg from 1 to 100 Hz?
%   B. Notch at about 700 Hz, about -35 dB deep. Does it really remove the plant resonance?
%   C. Phase lead up to about +50 deg above the notch?
%   D. "One skewed notch, or a symmetric notch + a lead filter, look the same." Is that true?
%
% HOW MY METHOD IS DIFFERENT
%   The report reads the elements from the Bode plot of C = CS/S (Welch, with windows).
%   I calculate C directly as u/e, with one FFT of the full recording. In the controller
%   e is the input and u the output, so I do not need r, S or CS for this.
clear; close all; clc;
D  = load(findData('MSD2026_Signals_for_CLSysID.mat'));
fs = 1/30e-6;

%% 1. Controller C = u/e and plant P = y/u
[f, C] = fftRatio(D.e, D.e, D.u, fs, 1);        % direct: e -> u
[~, P] = fftRatio(D.r, D.u, D.y, fs, 1);        % via r, because of the noise in the loop
mag = 20*log10(abs(C));  ph = angle(C)*180/pi;

%% 2. A - integrator: fit a straight line through the magnitude
fprintf('A. Integrator\n');
for band = [2 20; 20 100]'
    in = f >= band(1) & f <= band(2);
    p  = polyfit(log10(f(in)), mag(in), 1);
    fprintf('   %3d-%3d Hz: slope %.1f dB/decade, mean phase %.0f deg   (ideal: -20 and -90)\n', ...
            band, p(1), mean(ph(in)));
end

%% 3. B - notch: where is it, how deep, and what does it do?
% The data is noisy here (u is very small), so I average over wider bands of 10 Hz
% and give a range instead of one exact frequency.
[fw, Cw] = fftRatio(D.e, D.e, D.u, fs, 10);  magW = 20*log10(abs(Cw));
bw = find(fw > 500 & fw < 1000);  depth = min(magW(bw));
bottom = fw(bw(magW(bw) < depth + 1.5));        % everything within 1.5 dB of the lowest point
b = find(f > 500 & f < 1000);
[~, i] = max(abs(P(b)));  fRes = f(b(i));
fprintf('\nB. Notch: about %.0f dB deep, bottom between %.0f and %.0f Hz. Plant resonance at %.0f Hz.\n', ...
        depth, min(bottom), max(bottom), fRes);
% Draw a straight line over the notch: this is what C would be without the notch.
% I continue the line from 20-100 Hz.
Cno = 10^(polyval(p, log10(fRes))/20);
at  = b(i);
fprintf('   |P*C| at the resonance: with notch %.1f dB, without notch about %+.1f dB\n', ...
        20*log10(abs(P(at)*C(at))), 20*log10(abs(P(at))*Cno));
fprintf('   Above 0 dB the loop has gain at the resonance, which is risky for stability.\n');

%% 4. C - phase lead above the notch
b = f > 800 & f < 5000;  phS = movmean(ph, 25);
[top, i] = max(phS(b));  fb = f(b);
fprintf('\nC. Highest phase: %+.0f deg at %.0f Hz   (report: about +50 deg)\n', top, fb(i));
% Is this lead near the crossover (|P*C| = 1), as the report says?
L = abs(P.*C);  cr = find(L(1:end-1) >= 1 & L(2:end) < 1 & f(1:end-1) > 20 & f(1:end-1) < 600, 1);
[~, ic] = min(abs(f - f(cr)));
fprintf('   Crossover: %.0f Hz. The phase of C there is %.0f deg, so there is NO lead at crossover.\n', f(cr), phS(ic));

%% 5. D - two different structures with exactly the same response
w = @(x) 2*pi*x;  s = 1j*w(f);
q = @(fx, z) s.^2/w(fx)^2 + 2*z*s/w(fx) + 1;              % second-order term
fz = 740;  zz = 0.09;  fp = 2500;  zp = 0.7;              % example values
skewed = q(fz, zz) ./ q(fp, zp);                          % one skewed notch
sym    = q(fz, zz) ./ q(fz, zp);                          % symmetric notch
lead   = q(fz, zp) ./ q(fp, zp);                          % lead filter
fprintf('\nD. Skewed notch against symmetric notch x lead: largest difference %.1e\n', ...
        max(abs(skewed - sym.*lead)./abs(skewed)));
fprintf('   The same response, so the Bode plot cannot show which one is used. Claim confirmed.\n');

%% 6. Figure
figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 12]);
subplot(2,1,1);  semilogx(f, mag, 'LineWidth', 1.2); hold on; grid on;
semilogx(f, polyval(p, log10(f)), 'k--');  xline(fRes, 'r:', 'plant resonance');
xlim([1 1e4]); ylim([-45 55]); ylabel('|C| [dB]'); legend('C = u/e', 'line without notch'); title('Own estimate of the controller');
subplot(2,1,2);  semilogx(f, ph, 'LineWidth', 1.2); hold on; grid on;
xline(f(cr), 'k:', 'crossover');  xlim([1 1e4]); ylim([-180 180]); yticks(-180:90:180);
xlabel('frequency [Hz]'); ylabel('phase [deg]');
saveFigure('C_check_q16');

%% ---------- helper function ----------
function [f, H] = fftRatio(r, in, out, fs, width)
% Transfer from "in" to "out" with ONE FFT of the full signal, averaged over bands.
    r = r(:)-mean(r);  in = in(:)-mean(in);  out = out(:)-mean(out);
    N = numel(r);  R = fft(r);  nb = round(width/(fs/N));      % FFT points per band
    A = movmean(fft(out).*conj(R), nb);  B = movmean(fft(in).*conj(R), nb);
    idx = (1 + round(nb/2) : nb : floor(N/2))';                % one point per band
    f = (idx-1)*fs/N;  H = A(idx)./B(idx);
end
