%% Q1.4  Find the plant and the controller, and judge how reliable they are
% -------------------------------------------------------------------------
% THE IDEA (derivation, Figure 2a, d = 0)
%   e = r - y,   u = C e,   y = P u (+ n)
%   => e = S r,  u = C S r,  y = T r      with S = 1/(1+PC), T = PC/(1+PC)
%   Dividing two measured responses removes the unknown parts:
%        T / CS  = [PC/(1+PC)] / [C/(1+PC)] = P        -> PLANT      P = H_ry / H_ru
%        CS / S  = [C/(1+PC)]  / [1/(1+PC)] = C        -> CONTROLLER C = H_ru / H_re
%        T / S   = PC = L                              -> open loop  L = H_ry / H_re
%   Because every response is estimated FROM r, noise that is not correlated
%   with r averages out ("indirect" closed-loop identification).
%
% WHAT THIS SCRIPT DOES (step by step)
%   Step 1  Load the responses from Q1.3 (results/frf.mat).
%   Step 2  Compute P and C for both window settings, and their random error:
%               eps_P ~ sqrt(eps_T^2 + eps_CS^2),  eps_C ~ sqrt(eps_CS^2 + eps_S^2)
%   Step 3  Plot P and C (both settings), grey where any coherence < 0.8.
%   Step 4  INDEPENDENT check 1: estimate P from the first and the second half
%           of the measurement separately (different data, same method).
%   Step 5  INDEPENDENT check 2: the "naive" open-loop estimate y/u (H_uy).
%           In closed loop this is biased, which shows why we need r.
%   Step 6  Save P and C for Q1.5 / Q1.6.
% OUTPUT
%   figures/q14_plant_controller.png, figures/q14_checks.png
%   results/plant_controller.mat, results/q14_log.txt
% -------------------------------------------------------------------------
clearvars; close all;
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))), 'common'));
P = msdPaths();
logFile = fullfile(P.results, 'q14_log.txt'); if exist(logFile,'file'), delete(logFile); end
diary(logFile); diary on;
fprintf('==== Q1.4  Plant and controller from closed-loop data ====\n');

%% Step 1 - load the closed-loop responses
F = load(fullfile(P.results, 'frf.mat'));

%% Step 2 - ratios
for k = {'A', 'B'}
    X = F.(k{1});
    X.P    = X.T ./ X.CS;
    X.C    = X.CS ./ X.S;
    X.L    = X.T ./ X.S;
    X.epsP = sqrt(X.epsT.^2 + X.epsCS.^2);
    X.epsC = sqrt(X.epsCS.^2 + X.epsS.^2);
    X.okP  = X.cohT > 0.8 & X.cohCS > 0.8;          % both parts of the ratio trustworthy
    X.okC  = X.cohCS > 0.8 & X.cohS > 0.8;
    F.(k{1}) = X;
end
A = F.A;  B = F.B;
fprintf('Plant P = H_ry/H_ru and controller C = H_ru/H_re (setting B, df = 1 Hz):\n');
fprintf('%8s | %8s %8s %6s %5s | %8s %8s %6s %5s\n', 'f [Hz]', '|P| dB', 'angle', 'eps', 'ok', '|C| dB', 'angle', 'eps', 'ok');
for fq = [2 5 10 20 50 100 200 300 400 500 600 700 750 800 900 1000 1200 1500 2000 2500 3000 4000 6000]
    [~, i] = min(abs(B.f - fq));
    fprintf('%8.0f | %8.2f %8.1f %6.3f %5d | %8.2f %8.1f %6.3f %5d\n', B.f(i), ...
        db(B.P(i)), angle(B.P(i))*180/pi, B.epsP(i), B.okP(i), ...
        db(B.C(i)), angle(B.C(i))*180/pi, B.epsC(i), B.okC(i));
end
% How different are A and B where both are trustworthy, and where not?
fB2A = @(x) interp1(B.f, x, A.f);
dP   = abs(db(A.P) - db(fB2A(B.P)));
good = A.okP & A.f > 20 & A.f < 4000 & fB2A(double(B.okP)) == 1;
bad  = A.f > 600 & A.f < 900;
fprintf('\n|P| difference between settings A and B: median %.2f dB where coherence > 0.8, median %.2f dB (max %.1f dB) in 600-900 Hz\n', ...
        median(dP(good)), median(dP(bad)), max(dP(bad)));
[pA, iA] = max(abs(A.P(A.f > 500 & A.f < 900)));  fA = A.f(A.f > 500 & A.f < 900);
[pB, iB] = max(abs(B.P(B.f > 500 & B.f < 900)));  fBb = B.f(B.f > 500 & B.f < 900);
fprintf('Resonance peak of P: setting A %.1f dB at %.0f Hz, setting B %.1f dB at %.0f Hz\n', db(pA), fA(iA), db(pB), fBb(iB));

%% Step 3 - figure: plant and controller
fig = newFig(17, 15);
plotRatio(1, A, B, 'P', 'okP', 'Plant P = H_{ry} / H_{ru}', [-60 30]);
plotRatio(2, A, B, 'C', 'okC', 'Controller C = H_{ru} / H_{re}', [-40 50]);
saveFig(fig, 'q14_plant_controller');

%% Step 4 - independent check 1: two halves of the data
S  = loadData();
tSplit = 9.23;                        % a sweep restart (see Q1.2): both halves contain whole sweeps
nw = 2^14;                            % df = 2 Hz, so each half still has ~25 averages
halves = {S.t < tSplit, S.t >= tSplit};
Ph = cell(1,2);
for h = 1:2
    idx = halves{h};
    r = S.r(idx) - mean(S.r(idx));  u = S.u(idx) - mean(S.u(idx));  y = S.y(idx) - mean(S.y(idx));
    [Hry, cy, fh] = frfEstimate(r, y, nw, S.fs);
    [Hru, cu]     = frfEstimate(r, u, nw, S.fs);
    Ph{h} = Hry ./ Hru;  okh{h} = cy > 0.8 & cu > 0.8; %#ok<SAGROW>
end
both = okh{1} & okh{2} & fh > 2 & fh < 5000;
dHalf = abs(db(Ph{1}) - db(Ph{2}));
fprintf('\nIndependent check 1 (first half t < %.2f s vs second half):\n', tSplit);
fprintf('   |P| difference: median %.2f dB, 95th percentile %.2f dB where both coherences > 0.8\n', ...
        median(dHalf(both)), prctile(dHalf(both), 95));
fprintf('   in 650-850 Hz (low coherence): median %.2f dB, max %.1f dB\n', ...
        median(dHalf(fh > 650 & fh < 850)), max(dHalf(fh > 650 & fh < 850)));

%% Step 5 - independent check 2: naive "open-loop" estimate from u to y
r = S.r - mean(S.r);  u = S.u - mean(S.u);  y = S.y - mean(S.y);
[Puy, cuy, fu] = frfEstimate(u, y, 2^15, S.fs);
dNaive = db(Puy) - db(B.P);
fprintf('\nIndependent check 2 (naive H_uy = S_uy/S_uu):\n');
for fq = [10 100 500 700 1000 3000 6000]
    [~, i] = min(abs(fu - fq));
    fprintf('   %5.0f Hz: naive %.1f dB vs indirect %.1f dB (difference %+.1f dB); -1/C would be %.1f dB\n', ...
            fu(i), db(Puy(i)), db(B.P(i)), dNaive(i), -db(B.C(i)));
end

fig = newFig(17, 12);
subplot(2,1,1);
semilogx(fh, db(Ph{1}), fh, db(Ph{2})); hold on;
semilogx(fu, db(Puy), 'k:', 'LineWidth', 1);
semilogx(B.f, -db(B.C), 'Color', [0.6 0.6 0.6]);
xlim([2 9000]); ylim([-60 30]); ylabel('|P| [dB]');
legend('indirect, 1st half', 'indirect, 2nd half', 'naive y/u (biased)', '1/|C|', 'Location', 'southwest');
title('Checks on the plant estimate');
subplot(2,1,2);
semilogx(fh, angle(Ph{1})*180/pi, '.', fh, angle(Ph{2})*180/pi, '.', 'MarkerSize', 3); hold on;
semilogx(fu, angle(Puy)*180/pi, 'k.', 'MarkerSize', 2);
xlim([2 9000]); ylim([-180 180]); yticks(-180:90:180);
xlabel('frequency [Hz]'); ylabel('phase P [deg]');
saveFig(fig, 'q14_checks');

%% Step 6 - save
pc.f = B.f; pc.P = B.P; pc.C = B.C; pc.L = B.L; pc.S = B.S; pc.T = B.T; pc.CS = B.CS;
pc.okP = B.okP; pc.okC = B.okC; pc.epsP = B.epsP; pc.epsC = B.epsC;
pc.cohT = B.cohT; pc.cohCS = B.cohCS; pc.cohS = B.cohS;
pc.fA = A.f; pc.PA = A.P; pc.CA = A.C;
save(fullfile(P.results, 'plant_controller.mat'), '-struct', 'pc');
fprintf('\nSaved results/plant_controller.mat\n');
diary off;

%% ---- local helpers -----------------------------------------------------
function d = db(x), d = 20*log10(abs(x)); end

function plotRatio(col, A, B, field, okField, ttl, yl)
    subplot(2,2,col);
    semilogx(A.f, db(A.(field)), 'Color', [0.30 0.75 0.93]); hold on;
    Bm = db(B.(field));  Bbad = Bm;  Bbad(B.(okField)) = NaN;  Bm(~B.(okField)) = NaN;
    semilogx(B.f, Bm, 'Color', [0 0.30 0.60]);
    semilogx(B.f, Bbad, 'Color', [0.75 0.75 0.75]);
    xlim([1 9000]); ylim(yl); ylabel('magnitude [dB]'); title(ttl);
    if col == 1, legend('A: df = 8 Hz', 'B: df = 1 Hz', 'B, coherence < 0.8', 'Location', 'southwest'); end
    subplot(2,2,col+2);
    ph = angle(B.(field))*180/pi;  phb = ph;  phb(B.(okField)) = NaN;  ph(~B.(okField)) = NaN;
    semilogx(A.f, angle(A.(field))*180/pi, '.', 'Color', [0.30 0.75 0.93], 'MarkerSize', 3); hold on;
    semilogx(B.f, ph, '.', 'Color', [0 0.30 0.60], 'MarkerSize', 3);
    semilogx(B.f, phb, '.', 'Color', [0.75 0.75 0.75], 'MarkerSize', 3);
    xlim([1 9000]); ylim([-180 180]); yticks(-180:90:180);
    xlabel('frequency [Hz]'); ylabel('phase [deg]');
end
