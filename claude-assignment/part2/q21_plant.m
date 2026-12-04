%% Q2.1  Understand the design plant
% -------------------------------------------------------------------------
% WHAT THIS SCRIPT DOES (step by step)
%   Step 1  Load the design plant from the .mat file AND from the .csv file
%           and check that they are the same.
%   Step 2  Convert to zero-pole-gain form (numerically safe) and list every
%           pole and zero as a frequency [Hz] and a damping ratio.
%   Step 3  Bode plot with the EXACT 220 us delay, and the same plant without
%           the delay (to see how much phase the delay costs).
%   Step 4  Phase budget: how much phase each element costs at 100-1000 Hz.
%   Step 5  What limits the bandwidth: the highest cross-over a plain
%           integrator controller could reach if the resonance were NOT there.
% OUTPUT
%   figures/q21_plant.png, results/q21_log.txt
% -------------------------------------------------------------------------
clearvars; close all;
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))), 'common'));
P = msdPaths();
logFile = fullfile(P.results, 'q21_log.txt'); if exist(logFile,'file'), delete(logFile); end
diary(logFile); diary on;
fprintf('==== Q2.1  The design plant ====\n');

%% Step 1 - load and cross-check
[G, info] = loadPlant();                      % G = plant in zpk form, with InputDelay
fprintf('Input delay = %.0f us, sample time = %g (0 = continuous time)\n', info.delay*1e6, info.Ts);
fprintf('Largest relative difference .mat vs .csv frequency response: %.2e\n', info.maxRelDiffMatVsCsv);
G0 = G;  G0.InputDelay = 0;                   % the same plant without the delay
fprintf('DC gain = %.4f (%.2f dB)\n', dcgain(G0), 20*log10(dcgain(G0)));

%% Step 2 - poles and zeros as frequencies and damping
pl = pole(G0);
zz = zero(G0);
fprintf('\nPOLES:\n');
printRoots(pl);
fprintf('ZEROS:\n');
printRoots(zz);
fprintf('Relative degree (poles - zeros) = %d -> high-frequency slope %d dB/decade\n', ...
        numel(pl) - numel(zz), -20*(numel(pl) - numel(zz)));

%% Step 3 - Bode plot
f  = logspace(0, log10(2e4), 20000);  w = 2*pi*f;
H  = squeeze(freqresp(G,  w));
H0 = squeeze(freqresp(G0, w));
ph  = unwrap(angle(H))*180/pi;  ph0 = unwrap(angle(H0))*180/pi;
fig = newFig(17, 14);
subplot(2,1,1);
semilogx(f, 20*log10(abs(H)), 'k', 'LineWidth', 1.4); hold on;
fpz = [490 1000 1378 1532 2144 2615 2740 4000];
lbl = {'res 490', 'zero 1000', 'pole 1378', 'anti-res 1532', 'res 2144', 'anti-res 2615', 'res 2740', 'pole 4000'};
for k = 1:numel(fpz)
    xline(fpz(k), ':', 'Color', [0.5 0.5 0.5]);
    text(fpz(k)*1.03, -58, lbl{k}, 'Rotation', 90, 'FontSize', 9, 'Color', [0.35 0.35 0.35]);
end
xlim([1 2e4]); ylim([-60 15]); ylabel('|P| [dB]');
title('Design plant P(s) with its 220 \mus input delay');
subplot(2,1,2);
semilogx(f, ph, 'k', 'LineWidth', 1.4); hold on;
semilogx(f, ph0, '--', 'Color', [0 0.45 0.74]);
yline(-180, 'r:');
xlim([1 2e4]); ylim([-1080 30]); yticks(-1080:180:0);
xlabel('frequency [Hz]'); ylabel('phase [deg]');
legend('with delay (exact)', 'without the delay', 'Location', 'southwest');
saveFig(fig, 'q21_plant');

% peak heights relative to the DC level
for fr = [490 2144 2740]
    band = f > 0.9*fr & f < 1.1*fr;
    [pk, ip] = max(abs(H(band)));  fb = f(band);
    fprintf('Peak near %4d Hz: %.1f dB at %.0f Hz = %+.1f dB above the DC level\n', fr, 20*log10(pk), fb(ip), ...
            20*log10(pk/dcgain(G0)));
end
fprintf('Plant phase reaches -180 deg first at %.0f Hz (with delay) / %.0f Hz (without)\n', ...
        f(find(ph < -180, 1)), f(find(ph0 < -180, 1)));

%% Step 4 - phase budget
fprintf('\nPhase budget [deg]:\n');
fprintf('%8s %10s %12s %12s %14s %12s %10s\n', 'f [Hz]', 'delay', 'res 490 Hz', 'pole 1378', 'zero 1000', 'other', 'total');
for fq = [100 200 300 400 500 1000]
    s1 = 1j*2*pi*fq;
    dDelay = -360*fq*info.delay;
    dRes   = angle(1/((s1/(2*pi*490))^2 + 2*0.1*s1/(2*pi*490) + 1))*180/pi;
    dP1378 = -atan(fq/1378)*180/pi;
    dZ1000 =  atan(fq/1000)*180/pi;
    tot    = angle(squeeze(freqresp(G, 2*pi*fq)))*180/pi;
    tot    = tot - 360*round((tot - (dDelay + dRes + dP1378 + dZ1000))/360);
    fprintf('%8d %10.1f %12.1f %12.1f %14.1f %12.1f %10.1f\n', fq, dDelay, dRes, dP1378, dZ1000, ...
            tot - dDelay - dRes - dP1378 - dZ1000, tot);
end

%% Step 5 - what limits the bandwidth?
% (a) a plain integrator C = ki/s: the phase is -90 deg + plant phase.
%     The loop phase reaches -180 deg where the plant phase is -90 deg.
i90  = find(ph  < -90, 1);  i90b = find(ph0 < -90, 1);
fprintf('\nPlant phase passes -90 deg at %.0f Hz (with delay) and %.0f Hz (without delay)\n', f(i90), f(i90b));
fprintf('   -> with an integrator, the loop phase is -180 deg there, right at the 490 Hz resonance peak.\n');
% (b) if the resonance were perfectly removed, the remaining delay + RC pole still limit:
Grest = zpk(-2*pi*1000, [-2*pi*1378, -2*pi*4000], dcgain(G0)*2*pi*1378*2*pi*4000/(2*pi*1000), 'InputDelay', info.delay);
phR   = unwrap(angle(squeeze(freqresp(Grest, w))))*180/pi;
fprintf('Without ANY resonance (only delay + 1000 Hz zero + 1378/4000 Hz poles) the phase is -90 deg at %.0f Hz\n', ...
        f(find(phR < -90, 1)));
fprintf('   -> even then an integrator loop has its phase cross-over near 1 kHz: the delay sets the final limit.\n');
diary off;

%% ---- local helper ------------------------------------------------------
function printRoots(r)
    r = r(imag(r) >= 0);                       % one of each complex pair
    [~, k] = sort(abs(r));  r = r(k);
    for i = 1:numel(r)
        fn = abs(r(i))/(2*pi);  z = -real(r(i))/abs(r(i));
        if abs(imag(r(i))) < 1e-6*abs(r(i)), kind = 'real'; else, kind = 'complex pair'; end
        fprintf('   %8.1f Hz   zeta = %6.3f   (%s)\n', fn, z, kind);
    end
end
