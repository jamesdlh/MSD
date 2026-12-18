function B = deb_budget(M, C)
%DEB_BUDGET  Dynamic error budget of the measured output y for controller C (r = 0).
%   y = PS*d + S*n          (measured output; e = -y, so the same RMS)
%   x = PS*d - T*n          (true stage position, for comparison)
%
%   PSDs are single-sided periodograms of the whole record (rectangular window).
%   The record holds an integer number of periods of every tone in the data
%   (20, 1480 and 2000 Hz are multiples of df = 3.33 Hz), so there is no leakage
%   and Parseval holds exactly: sum(Phi)*df = var(signal).
%
%   Two ways to add the sources:
%     'rss'      Phi_y = |PS|^2 Phi_d + |S|^2 Phi_n      (DEB assumption: d, n uncorrelated)
%     'coherent' Y = PS*D + S*N with complex spectra      (keeps any correlation, exact)
    N  = numel(M.d);  fs = M.fs;  df = fs/N;
    k  = (0:N/2)';    f = k*df;
    D  = fft(M.d - mean(M.d));  D = D(k+1);
    Nn = fft(M.n - mean(M.n));  Nn = Nn(k+1);
    w2 = 2*ones(size(f));  w2([1 end]) = 1;                 % single-sided factor
    psd = @(X) w2 .* abs(X).^2 / (N*fs);                     % [unit^2/Hz]

    L  = squeeze(freqresp(C*M.P, 2*pi*f(2:end)));
    S  = [0; 1./(1 + L)];                                    % integrator: S(0) = 0
    T  = 1 - S;
    P  = [0; squeeze(freqresp(M.P, 2*pi*f(2:end)))];
    PS = P .* S;

    B.f = f;  B.df = df;  B.S = S;  B.T = T;  B.PS = PS;
    B.Phi_d = psd(D);   B.Phi_n = psd(Nn);
    B.Phi_yd = abs(PS).^2 .* B.Phi_d;                        % d -> y
    B.Phi_yn = abs(S).^2  .* B.Phi_n;                        % n -> y
    B.Phi_y  = B.Phi_yd + B.Phi_yn;                          % rss assumption
    B.Phi_y_coh = psd(PS.*D + S.*Nn);                        % exact, with correlation
    B.Phi_x_coh = psd(PS.*D - T.*Nn);                        % true stage position
    cps = @(Phi) cumsum(Phi)*df;
    B.CPS_yd = cps(B.Phi_yd);  B.CPS_yn = cps(B.Phi_yn);  B.CPS_y = cps(B.Phi_y);
    B.CPS_y_coh = cps(B.Phi_y_coh);  B.CPS_x_coh = cps(B.Phi_x_coh);
    B.rms_d = sqrt(B.CPS_yd(end));  B.rms_n = sqrt(B.CPS_yn(end));
    B.rms_y = sqrt(B.CPS_y(end));   B.rms_y_coh = sqrt(B.CPS_y_coh(end));
    B.rms_x = sqrt(B.CPS_x_coh(end));
    B.D = D;  B.N = Nn;  B.N_samples = N;
end
