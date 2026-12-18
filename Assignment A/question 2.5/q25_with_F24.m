%% Question 2.5 - final design with the feedforward F of question 2.4
% F is exactly the formula of 2.4: DC gain + 490 Hz mode + 2nd-order low-pass at 3 kHz.
% There is NO extra 2144 Hz notch in F. The feedback controller C is the final 2.5 design.
clearvars; close all;
here = fileparts(mfilename('fullpath'));
S = load(fullfile(here, '..', 'claude-assignment', 'data', 'MSD2026_Plant_tf.mat'));
fn = fieldnames(S);  P = zpk(S.(fn{1}));       % plant with the exact 220 us delay
P0 = P;  P0.InputDelay = 0;  tau = totaldelay(P);
s = tf('s');

%% Controllers
notch = @(fz,zz,fp,zp) zpk((s^2/(2*pi*fz)^2 + 2*zz*s/(2*pi*fz) + 1) / ...
                           (s^2/(2*pi*fp)^2 + 2*zp*s/(2*pi*fp) + 1));
N2   = notch(2144, 0.02, 2144, 0.3);
C22  = 4080/s * notch(490, 0.1, 2500, 0.3) * N2;     % Q2.2 design
Cfin = 2600/s * notch(490, 0.1, 3000, 0.3) * N2;     % final design

%% Feedforward of question 2.4
K0 = dcgain(P0);  w0 = 2*pi*490;  z0 = 0.1;  fLP = 3000;
F    = zpk((1/K0) * (s^2/w0^2 + 2*z0*s/w0 + 1) / (s/(2*pi*fLP) + 1)^2);
Fold = F * N2;                                       % old 2.5 version, only to compare

%% Noise requirement |S| < 1.5 (F has no influence on this)
f = logspace(0, log10(2e4), 40000)';
A = loopNumbers(C22, P, f);  B = loopNumbers(Cfin, P, f);
fprintf('Q2.2 : fc %.1f Hz PM %.1f GM %.1f dB max|S| %.2f dB = %.2f, max|T| %.2f dB\n', A.fc,A.PM,A.GM,20*log10(A.Sm),A.Sm,20*log10(A.Tm));
fprintf('final: fc %.1f Hz PM %.1f GM %.1f dB max|S| %.2f dB = %.2f at %.0f Hz, max|T| %.2f dB, stable %d\n', B.fc,B.PM,B.GM,20*log10(B.Sm),B.Sm,B.fS,20*log10(B.Tm), ...
        isstable(feedback(pade(Cfin*P,10),1)));
fig = makeFig(17, 17);  th = linspace(0, 2*pi, 400);
subplot(2,1,1);
semilogx(f, 20*log10(abs(A.S)), '--', 'Color', [.6 .6 .6], 'LineWidth', 1.2); hold on;
semilogx(f, 20*log10(abs(B.S)), 'Color', [0 .45 .74], 'LineWidth', 1.4);
semilogx(f, 20*log10(abs(B.T)), 'Color', [.85 .33 .10], 'LineWidth', 1.4);
yline(20*log10(1.5), 'r-', '1.5 = 3.52 dB', 'LabelHorizontalAlignment', 'left', 'LabelVerticalAlignment', 'bottom');
yline(6, 'k:', '6 dB (MM)', 'LabelHorizontalAlignment', 'left');
xlim([1 2e4]); ylim([-40 10]); grid on; xlabel('frequency [Hz]'); ylabel('magnitude [dB]');
legend('|S| = |n \rightarrow y|, Q2.2 design', '|S| = |n \rightarrow y|, final design', '|T|, final design', 'Location', 'southwest');
title('Noise requirement |n \rightarrow y| < 1.5');
subplot(2,1,2);
plot(real(A.L), imag(A.L), '--', 'Color', [.6 .6 .6], 'LineWidth', 1.2); hold on;
plot(real(B.L), imag(B.L), 'Color', [0 .45 .74], 'LineWidth', 1.4);
plot(-1 + cos(th)/1.5, sin(th)/1.5, 'r-');  plot(-1 + .5*cos(th), .5*sin(th), 'k:');
plot(-1, 0, 'r+', 'MarkerSize', 12, 'LineWidth', 2);
axis equal; xlim([-2 .5]); ylim([-1.5 .8]); grid on; xlabel('Re L'); ylabel('Im L');
legend('Q2.2 design', 'final design', '|S| = 1.5 circle (radius 0.67)', 'MM circle (radius 0.5)', '-1', 'Location', 'eastoutside');
save150(fig, fullfile(here, 'q25_noise.png'));

%% Time simulations: old F and 2.4 F, for a 2 ms move (as in 2.4) and a 1 ms move
dt = 0.25e-6;  Tcl = feedback(Cfin*P, 1);  PS = feedback(P, Cfin);
for Tm = [2e-3 1e-3]
  [t, r] = ref(Tm, 1e-3, 12e-3, dt);
  yFB = lsim(Tcl, r, t);
  rA  = interp1(t, r, t + tau, 'linear', r(end));    % reference known 220 us earlier
  for v = 1:2
    if v == 1, Fx = Fold; nm = 'old F (with notch)'; else, Fx = F; nm = 'F of 2.4'; end
    ff = lsim(Fx, r, t);   y = yFB + lsim(PS, ff, t);
    fA = lsim(Fx, rA, t);  yA = yFB + lsim(PS, fA, t);
    u  = ff + lsim(Cfin, r - y, t);
    [fm, im] = max(abs(ff));  [em, ie] = max(abs(r - y));
    late = t > 1e-3 + Tm + 3e-3;
    k2 = find(abs(r - y) > 0.2, 1, 'last');  k2b = find(abs(r - yFB) > 0.2, 1, 'last');
    fprintf(['\n%g ms, %s\n  max|f| %.2f V at %.2f ms (static %.2f)\n  max|e| FB %.2f, FB+FF %.2f (at %.2f ms), preview %.2f V\n' ...
             '  rms e over 12 ms FB %.3f, FB+FF %.3f, preview %.3f V\n  max y FB %.2f, FB+FF %.2f, preview %.2f V\n  |e|<0.2 V after t = %.2f ms (FB only %.2f)\n  max|u| %.2f V, min u %.2f V, late ringing p-p %.4f V\n'], ...
        Tm*1e3, nm, fm, t(im)*1e3, 10/K0, max(abs(r-yFB)), em, t(ie)*1e3, max(abs(r-yA)), rms(r-yFB), rms(r-y), rms(r-yA), ...
        max(yFB), max(y), max(yA), t(k2)*1e3, t(k2b)*1e3, max(abs(u)), min(u), max(y(late))-min(y(late)));
    yo = P*F;                                          %#ok<NASGU>
    if v == 2
      eo = r - lsim(P*Fx, r, t);
      fprintf('  feedforward only, no feedback: max|e| %.2f V;  with Q2.2 feedback: %.2f V;  tau*max(dr/dt) = %.2f V\n', max(abs(eo)), ...
         max(abs(r - lsim(feedback(C22*P,1), r, t) - lsim(feedback(P,C22), ff, t))), tau*1.875*10/Tm);
      tag = ''; if Tm == 1e-3, tag = '_1ms'; end
      fig = makeFig(17, 11);
      plot(t*1e3, r, 'k', t*1e3, ff, 'LineWidth', 1.4); hold on; grid on;
      yline(30, 'r--', '30 V limit');  plot(t(im)*1e3, ff(im), 'o', 'Color', [.85 .33 .10], 'LineWidth', 1.4);
      xlim([0 8]); ylim([-2 35]); xlabel('time [ms]'); ylabel('voltage [V]');
      legend('reference r', 'feedforward f', '', 'max |f|', 'Location', 'east');
      title(sprintf('0 \\rightarrow 10 V in %g ms (minimum jerk): max |f| = %.1f V', Tm*1e3, fm));
      save150(fig, fullfile(here, ['q25_feedforward' tag '.png']));
      fig = makeFig(17, 13);  g = [.6 .6 .6]; b = [0 .45 .74]; gr = [.47 .67 .19];
      subplot(2,1,1); plot(t*1e3, r, 'k:', 'LineWidth', 1.3); hold on; plot(t*1e3, yFB, 'Color', g, 'LineWidth', 1.3);
      plot(t*1e3, y, 'Color', b, 'LineWidth', 1.4); plot(t*1e3, yA, '--', 'Color', gr, 'LineWidth', 1.4);
      xlim([0 8]); grid on; ylabel('[V]'); title(sprintf('Final design: 0 \\rightarrow 10 V in %g ms', Tm*1e3));
      legend('r', 'y, feedback only', 'y, feedback + feedforward', 'y, FB + FF with 220 \mus preview', 'Location', 'southeast');
      subplot(2,1,2); plot(t*1e3, r-yFB, 'Color', g, 'LineWidth', 1.3); hold on;
      plot(t*1e3, r-y, 'Color', b, 'LineWidth', 1.4); plot(t*1e3, r-yA, '--', 'Color', gr, 'LineWidth', 1.4);
      xlim([0 8]); grid on; xlabel('time [ms]'); ylabel('e = r - y [V]');
      legend('feedback only', 'feedback + feedforward', 'FB + FF with preview', 'Location', 'northeast');
      save150(fig, fullfile(here, ['q25_final_time' tag '.png']));
    end
  end
end

%% How fast may the reference be before |f| reaches 30 V?
fprintf('\nmax|f| with the F of 2.4:\n');
pk = @(Tm) peakF(F, Tm, dt);
for Tm = [0.25 0.4 0.5 0.75 1 2 5]*1e-3, fprintf('  %.2f ms: %.2f V\n', Tm*1e3, pk(Tm)); end
fprintf('  limit: 30 V is reached at a move time of %.3f ms\n', 1e3*fzero(@(x) pk(x) - 30, [0.25e-3 0.6e-3]));
fprintf('  raw 10 V step: %.0f V\n', 10*(fLP/490)^2/K0);
om = 2*pi*[10 50 100 200 300 500 1000]';
H = @(G) squeeze(freqresp(G, om));  SB = 1./(1 + H(Cfin*P));
fprintf('\n f [Hz]   |S| dB   |S(1-PF)| dB\n'); fprintf('%6.0f %8.1f %8.1f\n', [om/(2*pi) 20*log10(abs(SB)) 20*log10(abs(SB.*(1-H(P*F))))]');
fx = logspace(1,3.5,4000)'; h = squeeze(freqresp(P*F, 2*pi*fx)); ix = find(abs(1-h) > 1, 1); fprintf('feedforward makes the error larger above %.0f Hz\n', fx(ix));

function m = loopNumbers(C, P, f)
  m.L = squeeze(freqresp(C*P, 2*pi*f));  m.S = 1./(1+m.L);  m.T = m.L.*m.S;
  i = find(abs(m.L(1:end-1)) >= 1 & abs(m.L(2:end)) < 1);  ph = unwrap(angle(m.L))*180/pi;
  m.fc = f(i(end));  m.PM = min(mod(ph(i) + 360, 360) - 180);
  j = find(diff(floor((ph + 180)/360)) ~= 0);  m.GM = min(-20*log10(abs(m.L(j))));
  [m.Sm, q] = max(abs(m.S));  m.fS = f(q);  m.Tm = max(abs(m.T));
end
function [t, r] = ref(Tm, t0, tEnd, dt)
  t = (0:dt:tEnd)';  x = min(max((t - t0)/Tm, 0), 1);  r = 10*(10*x.^3 - 15*x.^4 + 6*x.^5);
end
function p = peakF(F, Tm, dt)
  [t, r] = ref(Tm, 0.5e-3, 0.5e-3 + Tm + 3e-3, dt);  p = max(abs(lsim(F, r, t)));
end
function fig = makeFig(w, h)
  fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 w h], 'Color', 'w', 'DefaultAxesFontSize', 11, 'DefaultLegendFontSize', 10);
  try, theme(fig, 'light'); catch, end
end
function save150(fig, name)
  exportgraphics(fig, name, 'Resolution', 200);  close(fig);
end
