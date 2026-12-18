%% ===================== QUESTION 1.3 (Updd) =====================
clear; close all; clc;

% 1. Load data (handles either struct D or standalone variables)
Sdata = load('MSD2026_Signals_for_CLSysID.mat');
if isfield(Sdata, 'D')
    D = Sdata.D;
    r = D.r(:); e = D.e(:); u = D.u(:); y = D.y(:);
else
    r = Sdata.r(:); e = Sdata.e(:); u = Sdata.u(:); y = Sdata.y(:);
end

Ts = 30e-6;          % Sampling period [s]
fs = 1 / Ts;         % Sampling frequency [Hz]
L  = numel(r);       % Total number of samples

% Remove mean (DC offset) to avoid DC leakage
r0 = r - mean(r);
e0 = e - mean(e);
u0 = u - mean(u);
y0 = y - mean(y);

% 2. Estimator settings (Hann window, 50% overlap)
Nwin = [8192, 32768];   % [short (low variance), long (high resolution)]
R    = struct();

fprintf('Total samples L = %d (%.2f s), fs = %.2f Hz\n', L, (L-1)*Ts, fs);
fprintf('-------------------------------------------------------------\n');

for j = 1:2
    Nw   = Nwin(j);
    nov  = Nw / 2;                      % 50% overlap
    win  = hann(Nw, 'periodic');        % Periodic Hann window (matches Q1.4)
    df   = fs / Nw;                     % Frequency resolution [Hz]
    nAvg = floor((L - Nw) / (Nw - nov)) + 1;

[R(j).S,  f] = tfestimate(r0, e0, win, nov, Nw, fs);   % r -> e (S)
[R(j).CS, ~] = tfestimate(r0, u0, win, nov, Nw, fs);   % r -> u (CS)
[R(j).T,  ~] = tfestimate(r0, y0, win, nov, Nw, fs);   % r -> y (T)

R(j).coh_S  = mscohere(r0, e0, win, nov, Nw, fs);
R(j).coh_CS = mscohere(r0, u0, win, nov, Nw, fs);
R(j).coh_T  = mscohere(r0, y0, win, nov, Nw, fs);
R(j).f      = f;
R(j).df     = df;
R(j).nAvg   = nAvg;

% Check |S| near 4 Hz to verify low-frequency bias comment
[~, idx4] = min(abs(f - 4));
fprintf('N = %5d | df = %.2f Hz | averages = %d | |S(%.2f Hz)| = %.1f dB\n', ...
        Nw, df, nAvg, f(idx4), 20*log10(abs(R(j).S(idx4))));


end

% Print frequency bands where coherence (long window) drops below 0.8
fL = R(2).f;
printBadBands('r -> y (T)',  fL, R(2).coh_T);
printBadBands('r -> e (S)',  fL, R(2).coh_S);
printBadBands('r -> u (CS)', fL, R(2).coh_CS);

% Colors (consistent and high-contrast in print)
cLong  = [0.00, 0.45, 0.74];   % Blue: long window (N = 32768)
cShort = [0.85, 0.10, 0.10];   % Red:  short window (N = 8192)

% 3. Figure 1: Frequency responses (y/r, e/r, u/r)
figFRF = figure('Name', 'Q1.3 Frequency Responses', 'Color', 'w', ...
'Units', 'centimeters', 'Position', [2, 2, 16, 13.5]);
tl1 = tiledlayout(figFRF, 3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

titles1 = {'T = y/r (tracking)', 'S = e/r (error rejection)', 'CS = u/r (control effort)'};
yLabs1  = {'|y/r| [dB]', '|e/r| [dB]', '|u/r| [dB]'};
fields1 = {'T', 'S', 'CS'};
yLims1  = {[-90, 10], [-50, 10], [-40, 10]};

for k = 1:3
ax = nexttile(tl1);
% Skip DC bin (f = 0) for log x-axis
m2 = R(2).f > 0;
m1 = R(1).f > 0;
semilogx(ax, R(2).f(m2), 20*log10(abs(R(2).(fields1{k})(m2))), ...
'Color', cLong, 'LineWidth', 0.9); hold(ax, 'on');
semilogx(ax, R(1).f(m1), 20*log10(abs(R(1).(fields1{k})(m1))), ...
'Color', cShort, 'LineWidth', 1.4);
ylabel(ax, yLabs1{k});
title(ax, titles1{k}, 'FontWeight', 'normal');
xlim(ax, [1, 1e4]);
ylim(ax, yLims1{k});
grid(ax, 'on');
if k == 1
legend(ax, ...
sprintf('Long window: N = 32768 (\Deltaf = %.2f Hz, %d avg)', R(2).df, R(2).nAvg), ...
sprintf('Short window: N = 8192 (\Deltaf = %.2f Hz, %d avg)', R(1).df, R(1).nAvg), ...
'Location', 'southwest');
end
if k == 3
xlabel(ax, 'Frequency [Hz]');
end
end

exportReportFig(figFRF, 'q13_frf.png');

% 4. Figure 2: Magnitude-squared coherence (r->y, r->e, r->u)
figCoh = figure('Name', 'Q1.3 Coherence', 'Color', 'w', ...
'Units', 'centimeters', 'Position', [2, 2, 16, 13.5]);
tl2 = tiledlayout(figCoh, 3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

cohFields = {'coh_T', 'coh_S', 'coh_CS'};
cohTitles = {'Coherence r \rightarrow y (T)', ...
'Coherence r \rightarrow e (S)', ...
'Coherence r \rightarrow u (CS)'};

for k = 1:3
ax = nexttile(tl2);
m2 = R(2).f > 0;
m1 = R(1).f > 0;
semilogx(ax, R(2).f(m2), R(2).(cohFields{k})(m2), ...
'Color', cLong, 'LineWidth', 0.9); hold(ax, 'on');
semilogx(ax, R(1).f(m1), R(1).(cohFields{k})(m1), ...
'Color', cShort, 'LineWidth', 1.4);
yline(ax, 0.8, 'k--', 'LineWidth', 1.0);
shadeLowCoh(ax, R(2).f, R(2).(cohFields{k}) < 0.8);
ylabel(ax, '\gamma^2 [-]');
title(ax, cohTitles{k}, 'FontWeight', 'normal');
xlim(ax, [1, 1e4]);
ylim(ax, [0, 1.05]);
yticks(ax, 0:0.2:1);
grid(ax, 'on');
if k == 1
legend(ax, 'Long window (N = 32768)', 'Short window (N = 8192)', ...
'\gamma^2 = 0.8 threshold', 'Location', 'southwest');
end
if k == 3
xlabel(ax, 'Frequency [Hz]');
end
end

exportReportFig(figCoh, 'q13_coherence.png');

%% ===================== LOCAL FUNCTIONS =====================
function exportReportFig(fig, filename)
% Force light theme if available (MATLAB R2025a+), white background,
% readable font sizes (>= 11 pt), and hide axes toolbars (no "..." dots).
if exist('theme', 'file')
theme(fig, 'light');
end
set(fig, 'Color', 'w');
axs = findall(fig, 'Type', 'axes');
set(axs, 'FontSize', 11, 'Color', 'w', 'XColor', 'k', 'YColor', 'k');
for i = 1:numel(axs)
if isprop(axs(i), 'Toolbar') && ~isempty(axs(i).Toolbar)
axs(i).Toolbar.Visible = 'off';
end
end
legs = findall(fig, 'Type', 'legend');
set(legs, 'FontSize', 10);
exportgraphics(fig, filename, 'BackgroundColor', 'white', 'Resolution', 300);
fprintf('Saved %s\n', filename);
end

function shadeLowCoh(ax, f, isBad)
yl = ylim(ax);
bad = isBad(:)' & f(:)' >= 1 & f(:)' <= 1e4;
d = diff([0, bad, 0]);
i1 = find(d == 1);
i2 = find(d == -1) - 1;
for m = 1:numel(i1)
h = patch(ax, [f(i1(m)), f(i2(m)), f(i2(m)), f(i1(m))], ...
[yl(1), yl(1), yl(2), yl(2)], ...
[0.88, 0.88, 0.88], 'EdgeColor', 'none', ...
'HandleVisibility', 'off');
uistack(h, 'bottom');
end
end

function printBadBands(label, f, coh)
fprintf('\nLow-coherence bands (gamma^2 < 0.8, 1-10 kHz) for %s:\n', label);
inRange = f >= 1 & f <= 1e4;
fR = f(inRange);
bad = coh(inRange)' < 0.8;
d = diff([0, bad, 0]);
i1 = find(d == 1);
i2 = find(d == -1) - 1;
if isempty(i1)
fprintf('  None\n');
else
for m = 1:numel(i1)
fprintf('  %.1f Hz - %.1f Hz (min gamma^2 = %.2f)\n', ...
fR(i1(m)), fR(i2(m)), min(coh(inRange & f >= fR(i1(m)) & f <= fR(i2(m)))));
end
end
end