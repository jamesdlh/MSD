function m = margins_msd2(C, P, f)
%MARGINS_MSD2  Loop numbers with the EXACT delay (freqresp uses e^{-j w tau}).
%   m = margins_msd2(C, P) or margins_msd2(C, P, f) with f in Hz.
%   Returns crossover fc (Hz), PM (deg), GM (dB), MM = max|S| (dB),
%   Smax = max|S| (the noise-to-output gain n -> y, requirement < 1.5),
%   Tmax (dB), and whether all Assignment A requirements are met.
    if nargin < 3, f = logspace(-1, log10(3e4), 60000)'; end
    L  = squeeze(freqresp(C*P, 2*pi*f));
    S  = 1./(1 + L);  T = L.*S;
    ph = unwrap(angle(L))*180/pi;
    ic = find(abs(L(1:end-1)) >= 1 & abs(L(2:end)) < 1);          % gain crossings
    m.fc = f(ic(end));
    m.PM = min(mod(ph(ic) + 180, 360));                               % distance to -180 deg
    jc = find(diff(floor((ph + 180)/360)) ~= 0);                      % phase crossings of -180 (mod 360)
    m.GM = min(-20*log10(abs(L(jc))));
    [m.Smax, k] = max(abs(S));  m.fS = f(k);
    m.MM   = 20*log10(m.Smax);
    m.Tmax = 20*log10(max(abs(T)));
    m.ok   = m.GM >= 6 && m.PM >= 30 && m.MM <= 6 && m.Smax < 1.5;
    m.f = f;  m.L = L;  m.S = S;  m.T = T;
end
