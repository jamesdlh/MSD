function [H, coh, f] = frfEstimate(x, y, nwin, fs)
%FRFESTIMATE  Non-parametric frequency response from x to y (Welch / H1 estimator).
%   H   = S_xy / S_xx  (MATLAB tfestimate, H1 estimator)
%   coh = magnitude-squared coherence between x and y (mscohere)
%   Settings (identical for every call, so results are comparable):
%     window  = Hann of length nwin samples
%     overlap = 50 % (nwin/2)
%     nfft    = nwin  -> frequency resolution df = fs/nwin
win  = hann(nwin, 'periodic');
nov  = nwin/2;
[H, f] = tfestimate(x, y, win, nov, nwin, fs);
coh    = mscohere(x, y, win, nov, nwin, fs);
end
