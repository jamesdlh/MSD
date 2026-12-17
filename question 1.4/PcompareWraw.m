%% ===================== QUESTION 1.4 =====================
% Plant P and controller C from the closed-loop measurement.
% Self-contained: loads the data and repeats the Q1.3 estimates it needs.

%% Setup: load the data, time vector and sample frequency
clear; close all; clc;
D  = load('MSD2026_Signals_for_CLSysID.mat');
r  = D.r(:);  y = D.y(:);  u = D.u(:);  e = D.e(:);
Ts = 30e-6;  fs = 1/Ts;                    % sample time [s] and frequency [Hz]
N  = numel(r);  t = (0:N-1)' * Ts;         % time [s]

%% Closed-loop estimates S, CS, T (same settings as Q1.3)
r0 = detrend(r, 0);  y0 = detrend(y, 0);  u0 = detrend(u, 0);  e0 = detrend(e, 0);
nfft = 2^nextpow2(N/16);  win = hann(nfft);  noverlap = nfft/2;
[Ter, f] = tfestimate(r0, e0, win, noverlap, nfft, fs);   % r -> e  (S)
 Tur     = tfestimate(r0, u0, win, noverlap, nfft, fs);   % r -> u  (CS)
 Tyr     = tfestimate(r0, y0, win, noverlap, nfft, fs);   % r -> y  (T)
Cer = mscohere(r0, e0, win, noverlap, nfft, fs);
Cur = mscohere(r0, u0, win, noverlap, nfft, fs);
Cyr = mscohere(r0, y0, win, noverlap, nfft, fs);
ok  = min([Cer Cur Cyr], [], 2) > 0.8;     % reliable frequencies
k   = f > 0;  f = f(k);                    % drop 0 Hz for the log axis

%% 1.4a - Compute P and C
P = Tyr(k) ./ Tur(k);   % T / CS   plant
C = Tur(k) ./ Ter(k);   % CS / S   controller
L = Tyr(k) ./ Ter(k);   % T / S    open loop (optional)
okk = ok(k);            % coherence mask, also without 0 Hz

Pok = P;  Pok(~okk) = NaN;                 % copy with untrusted points removed
Cok = C;  Cok(~okk) = NaN;
grey = [0.8 0.8 0.8];  blue = [0 0.45 0.74];

%% 1.4b - Bode (magnitude + phase) of P (left) and C (right)
figPC = figure('Name', 'Plant and controller', 'Units', 'centimeters', 'Position', [2 2 24 15]);
tiledlayout(2, 2, 'TileSpacing', 'compact');

nexttile;                                  % |P|
semilogx(f, 20*log10(abs(P)),   'Color', grey, 'LineWidth', 1); hold on;
semilogx(f, 20*log10(abs(Pok)), 'Color', blue, 'LineWidth', 1.5);
ylabel('Magnitude [dB]'); title('Plant P = T/CS'); grid on;

nexttile;                                  % |C|
semilogx(f, 20*log10(abs(C)),   'Color', grey, 'LineWidth', 1); hold on;
semilogx(f, 20*log10(abs(Cok)), 'Color', blue, 'LineWidth', 1.5);
ylabel('Magnitude [dB]'); title('Controller C = CS/S'); grid on;

nexttile;                                  % phase P
semilogx(f, angle(P)*180/pi,   'Color', grey, 'LineWidth', 1); hold on;
semilogx(f, angle(Pok)*180/pi, 'Color', blue, 'LineWidth', 1.5);
ylabel('Phase [deg]'); xlabel('Frequency [Hz]'); grid on;
ylim([-180 180]); yticks(-180:90:180);

nexttile;                                  % phase C
semilogx(f, angle(C)*180/pi,   'Color', grey, 'LineWidth', 1); hold on;
semilogx(f, angle(Cok)*180/pi, 'Color', blue, 'LineWidth', 1.5);
ylabel('Phase [deg]'); xlabel('Frequency [Hz]'); grid on;
ylim([-180 180]); yticks(-180:90:180);

legend('all points', 'coherence > 0.8', 'Location', 'southwest');
set(findobj(figPC, 'Type', 'axes'), 'XLim', [1 1e4]);
reportStyle(figPC, 'q14_plant_controller');

%% 1.4c - y against u in the 1 Hz part (static gain and hysteresis)
[b, a] = butter(2, 30/(fs/2));             % low-pass filter at 30 Hz
uf = filtfilt(b, a, u);                    % filtfilt: no phase shift
yf = filtfilt(b, a, y);
i1 = t > 0.1 & t < 2.1;                    % slow part, skip the edges

figYU = figure('Name', 'y against u', 'Units', 'centimeters', 'Position', [2 2 12 10]);
plot(u(i1), y(i1), 'Color', grey); hold on;          % raw, grey
plot(uf(i1), yf(i1), 'k', 'LineWidth', 1.5);         % filtered, black
xlabel('u [V]'); ylabel('y [V]'); grid on;
legend('raw', 'low-pass 30 Hz', 'Location', 'northwest'); title('y against u, 1 Hz part');
p = polyfit(uf(i1), yf(i1), 1);
fprintf('Static gain (slope of y against u) = %.2f\n', p(1));
reportStyle(figYU, 'q14_y_against_u');

%% 1.4d - P for two window settings: short N = 8192, long N = 32768
Nwin = [8192 32768];
R = struct();
for j = 1:2
    Nw  = Nwin(j);
    w2  = hann(Nw, 'periodic');  nov = Nw/2;                 % Hann window, 50 % overlap
    [Hru, fw] = tfestimate(r0, u0, w2, nov, Nw, fs);         % CS = u/r
     Hry      = tfestimate(r0, y0, w2, nov, Nw, fs);         % T  = y/r
    cru = mscohere(r0, u0, w2, nov, Nw, fs);                 % coherence r -> u
    cry = mscohere(r0, y0, w2, nov, Nw, fs);                 % coherence r -> y
    R(j).f   = fw;
    R(j).P   = Hry ./ Hru;                                   % P = T / CS
    R(j).coh = min(cru, cry);                                % P is only as good as the worse of the two
    R(j).ok  = R(j).coh > 0.8;                               % "good coherence"
end

% Difference between both settings, on the short window's frequency grid
dP   = 20*log10(abs(R(1).P)) - interp1(R(2).f, 20*log10(abs(R(2).P)), R(1).f);
okB  = interp1(R(2).f, double(R(2).ok), R(1).f, 'nearest') == 1;
good = R(1).ok & okB & R(1).f > 2;                           % good coherence in BOTH settings
bad  = ~good & R(1).f > 2 & R(1).f < 9500;
fprintf('|P| difference, good coherence: median %.2f dB, 95%% below %.2f dB\n', ...
        median(abs(dP(good))), prctile(abs(dP(good)), 95));
fprintf('|P| difference, poor coherence: median %.2f dB, max %.2f dB\n', ...
        median(abs(dP(bad))), max(abs(dP(bad))));
for j = 1:2
    ir = R(j).f > 600 & R(j).f < 900;   fr = R(j).f(ir);
    [pk, m] = max(abs(R(j).P(ir)));
    fprintf('N = %5d: resonance peak of |P| = %.1f dB at %.0f Hz\n', Nwin(j), 20*log10(pk), fr(m));
end

% Figure: |P|, phase of P and the difference; grey bands = poor coherence
cA = [0.30 0.60 1.00];   cB = [0.85 0.10 0.10];     % light blue (short), red (long)
figW = figure('Name', 'P two windows', 'Units', 'centimeters', 'Position', [2 2 17 15]);
tiledlayout(3, 1, 'TileSpacing', 'compact');

nexttile;
semilogx(R(1).f, 20*log10(abs(R(1).P)), 'Color', cA, 'LineWidth', 2.5); hold on;
semilogx(R(2).f, 20*log10(abs(R(2).P)), 'Color', cB, 'LineWidth', 0.8);
ylabel('|P| [dB]'); grid on; xlim([1 1e4]);
shadeBad(R(2).f, R(2).ok);
legend('short window, N = 8192', 'long window, N = 32768', 'Location', 'southwest');

nexttile;
semilogx(R(1).f, angle(R(1).P)*180/pi, 'Color', cA, 'LineWidth', 2.5); hold on;
semilogx(R(2).f, angle(R(2).P)*180/pi, 'Color', cB, 'LineWidth', 0.8);
ylabel('\angle P [deg]'); grid on;
xlim([1 1e4]); ylim([-180 180]); yticks(-180:90:180);
shadeBad(R(2).f, R(2).ok);

nexttile;
semilogx(R(1).f, dP, 'k');
ylabel('\Delta|P| [dB]'); xlabel('Frequency [Hz]'); grid on;
xlim([1 1e4]); ylim([-6 6]);
shadeBad(R(2).f, R(2).ok);
reportStyle(figW, 'q14_P_two_windows');

%% 1.4e - Coherence: where are P and C reliable?
cohE = cell(1, 2);  fE = cell(1, 2);
for j = 1:2                                % j, not k: k is the 0 Hz mask from above
    wj = hann(Nwin(j), 'periodic');
    [cohE{j}, fE{j}] = mscohere(r0, e0, wj, Nwin(j)/2, Nwin(j), fs);   % r -> e (S)
end

figCoh = figure('Name', 'Coherence', 'Units', 'centimeters', 'Position', [2 2 17 12]);
tiledlayout(2, 1, 'TileSpacing', 'compact');

% Top: coherence for P = T/CS (worst of r->u and r->y)
nexttile;
semilogx(R(1).f, R(1).coh, 'Color', cA, 'LineWidth', 1.5); hold on;
semilogx(R(2).f, R(2).coh, 'Color', cB, 'LineWidth', 0.8);
yline(0.8, 'k--', '\gamma^2 = 0.8', 'LabelHorizontalAlignment', 'left');
ylabel('\gamma^2'); title('For P: worst of r\rightarrowu, r\rightarrowy');
grid on; xlim([1 1e4]); ylim([0 1.05]);
legend('short window, N = 8192', 'long window, N = 32768', 'Location', 'southwest');

% Bottom: coherence for C = CS/S (r->e is the critical one at low frequency)
nexttile;
semilogx(fE{1}, cohE{1}, 'Color', cA, 'LineWidth', 1.5); hold on;
semilogx(fE{2}, cohE{2}, 'Color', cB, 'LineWidth', 0.8);
yline(0.8, 'k--', '\gamma^2 = 0.8', 'LabelHorizontalAlignment', 'left');
xlabel('Frequency [Hz]'); ylabel('\gamma^2'); title('For C: r\rightarrowe');
grid on; xlim([1 1e4]); ylim([0 1.05]);
reportStyle(figCoh, 'q14_coherence');

%% 1.4f - Validation: P and C straight from the raw time signals
% At every moment the sweep r plays one frequency. For a chosen frequency f0,
% take all samples where r is at ~f0, fit a sine (with r's own phase) to u, y
% and e, and divide the sines: P = y/u, C = u/e. No windows, no division by CS or S.
phi   = unwrap(angle(hilbert(r0)));           % phase of r at every sample
finst = [diff(phi); NaN] * fs / (2*pi);       % frequency of r at every sample [Hz]
finst = movmedian(finst, 31);                 % smooth out small jitter

fList = logspace(0, log10(4000), 40);         % ~11 per decade: bands of +-0.04 decade do not overlap
Praw  = nan(size(fList));  Craw = nan(size(fList));
for i = 1:numel(fList)
    sel = abs(log10(finst) - log10(fList(i))) < 0.04;    % samples where r is at ~f0
    X   = [sin(phi(sel)) cos(phi(sel)) ones(nnz(sel), 1)];
    cu  = X \ u(sel);   cy = X \ y(sel);   ce = X \ e(sel);   % sine in u, y and e
    su  = complex(cu(1), cu(2));  sy = complex(cy(1), cy(2));  se = complex(ce(1), ce(2));
    Praw(i) = sy / su;                                    % P = y-sine / u-sine
    Craw(i) = su / se;                                    % C = u-sine / e-sine
end

% Agreement in dB with the tfestimate result, split by trusted / untrusted
Pi  = interp1(f, P, fList);   Ci = interp1(f, C, fList);
oki = interp1(f, double(okk), fList, 'nearest') == 1;
dPr = abs(20*log10(abs(Praw ./ Pi)));   dCr = abs(20*log10(abs(Craw ./ Ci)));
fprintf('Raw vs tfestimate, coherence > 0.8: |P| median %.2f dB (max %.2f), |C| median %.2f dB (max %.2f)\n', ...
        median(dPr(oki)), max(dPr(oki)), median(dCr(oki)), max(dCr(oki)));
fprintf('Raw vs tfestimate, coherence < 0.8: |P| max %.2f dB, |C| max %.2f dB\n', ...
        max(dPr(~oki)), max(dCr(~oki)));

red = [0.85 0.10 0.10];
figV = figure('Name', 'Validation', 'Units', 'centimeters', 'Position', [2 2 24 15]);
tiledlayout(2, 2, 'TileSpacing', 'compact');

nexttile;                                  % |P|
semilogx(f, 20*log10(abs(P)),   'Color', grey, 'LineWidth', 1); hold on;
semilogx(f, 20*log10(abs(Pok)), 'Color', blue, 'LineWidth', 1.5);
semilogx(fList, 20*log10(abs(Praw)), 'o', 'Color', red, 'MarkerFaceColor', red, 'MarkerSize', 4);
ylabel('Magnitude [dB]'); title('Plant P'); grid on;

nexttile;                                  % |C|
semilogx(f, 20*log10(abs(C)),   'Color', grey, 'LineWidth', 1); hold on;
semilogx(f, 20*log10(abs(Cok)), 'Color', blue, 'LineWidth', 1.5);
semilogx(fList, 20*log10(abs(Craw)), 'o', 'Color', red, 'MarkerFaceColor', red, 'MarkerSize', 4);
ylabel('Magnitude [dB]'); title('Controller C'); grid on;

nexttile;                                  % phase P
semilogx(f, angle(P)*180/pi,   'Color', grey, 'LineWidth', 1); hold on;
semilogx(f, angle(Pok)*180/pi, 'Color', blue, 'LineWidth', 1.5);
semilogx(fList, angle(Praw)*180/pi, 'o', 'Color', red, 'MarkerFaceColor', red, 'MarkerSize', 4);
ylabel('Phase [deg]'); xlabel('Frequency [Hz]'); grid on;
ylim([-180 180]); yticks(-180:90:180);

nexttile;                                  % phase C
semilogx(f, angle(C)*180/pi,   'Color', grey, 'LineWidth', 1); hold on;
semilogx(f, angle(Cok)*180/pi, 'Color', blue, 'LineWidth', 1.5);
semilogx(fList, angle(Craw)*180/pi, 'o', 'Color', red, 'MarkerFaceColor', red, 'MarkerSize', 4);
ylabel('Phase [deg]'); xlabel('Frequency [Hz]'); grid on;
ylim([-180 180]); yticks(-180:90:180);

legend('tfestimate, all points', 'tfestimate, coherence > 0.8', 'raw time signals', ...
       'Location', 'northwest');
set(findobj(figV, 'Type', 'axes'), 'XLim', [1 1e4]);
reportStyle(figV, 'q14_validation');


%% ===================== LOCAL FUNCTIONS (must stay at the end) =====================
function reportStyle(fig, name)
% Light mode, fonts >= 10 pt, and save as PNG for the report.
    theme(fig, 'light');
    set(findall(fig, '-property', 'FontSize'), 'FontSize', 11);
    exportgraphics(fig, [name '.png'], 'Resolution', 300);
end

function shadeBad(f, ok)
% Shades the frequency bands with poor coherence (ok == false) in light grey,
% behind the lines that are already in the current axes.
    ax = gca;  hold(ax, 'on');
    yl = ylim(ax);  ylim(ax, yl);             % freeze the y-limits first
    bad = ~ok(:)' & f(:)' > 1;
    d   = diff([0 bad 0]);
    i1  = find(d == 1);   i2 = find(d == -1) - 1;
    for k = 1:numel(i1)
        h = patch(ax, [f(i1(k)) f(i2(k)) f(i2(k)) f(i1(k))], [yl(1) yl(1) yl(2) yl(2)], ...
                  [0.88 0.88 0.88], 'EdgeColor', 'none', 'HandleVisibility', 'off');
        uistack(h, 'bottom');                 % behind the lines
    end
end