function m = loopMetrics(C, P, f)
%LOOPMETRICS  All stability/robustness numbers of the loop L = C*P.
%   Computed on a dense frequency grid f [Hz] from the exact frequency
%   response (the 220 us input delay is included exactly, no Pade).
%
%   m.fc   cross-over frequency [Hz]  (|L| = 1, the LAST crossing)
%   m.PM   phase margin [deg]         (smallest over all |L| = 1 crossings)
%   m.GM   gain margin [dB]           (smallest over all -180 deg crossings)
%   m.MM   modulus margin, defined as  max_w |S(jw)| in dB,  S = 1/(1+L).
%          1/max|S| is the shortest distance from L(jw) to the point -1.
%          MM <= 6 dB  <=>  max|S| <= 2  <=>  distance to -1 >= 0.5.
%   m.Tpk  peak of the complementary sensitivity T = L/(1+L) [dB]
%   m.fbw  closed-loop bandwidth [Hz]: first frequency where |T| drops below -3 dB
%   m.stable  closed-loop stability (checked with a Pade(10) model + allmargin)
if nargin < 3, f = logspace(0, log10(15000), 30000); end
w  = 2*pi*f(:);
L  = squeeze(freqresp(C*P, w));
S  = 1./(1+L);   T = L./(1+L);
magL = abs(L);   phL = unwrap(angle(L))*180/pi;
% --- cross-over(s) ----------------------------------------------------
ic = find(magL(1:end-1) >= 1 & magL(2:end) < 1);
m.fcAll = f(ic);
if isempty(ic)                                        % |L| < 1 on the whole grid
    m.fc = 0;  m.PM = Inf;
else
    m.fc  = f(ic(end));
    pmAll = mod(phL(ic) + 180 + 180, 360) - 180;      % wrap to (-180,180]
    m.PM  = min(pmAll);
end
% --- phase cross-overs (-180 + k*360) -----------------------------------
k   = floor((phL + 180)/360);                         % which "branch"
ip  = find(diff(k) ~= 0);                             % phase passes -180 (mod 360)
if isempty(ip), m.GM = Inf; m.fpc = NaN;
else
    gm = -20*log10(magL(ip));
    [m.GM, j] = min(gm);  m.fpc = f(ip(j));
    m.GMall = gm(:)'; m.fpcAll = f(ip);
end
% --- sensitivity peaks ---------------------------------------------------
[Smax, iS] = max(abs(S));  m.MM = 20*log10(Smax);  m.fMM = f(iS);
[Tmax, iT] = max(abs(T));  m.Tpk = 20*log10(Tmax); m.fTpk = f(iT);
m.minDist = 1/Smax;
ib = find(abs(T) < 1/sqrt(2), 1, 'first');  m.fbw = f(ib);
% --- stability check with a Pade approximation of the delay ------------
Lp = pade(C*P, 10);
m.stable = isstable(feedback(Lp, 1));
m.f = f(:); m.L = L; m.S = S; m.T = T;
end
