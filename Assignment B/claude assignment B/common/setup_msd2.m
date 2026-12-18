function M = setup_msd2()
%SETUP_MSD2  Everything Assignment B carries over from Assignment A.
%   M = setup_msd2() returns a struct with
%     M.P    design plant u (V) -> y (um), WITH the exact input delay
%     M.P0   the same plant without the delay
%     M.tau  the input delay (s), 220 us
%     M.C1   final feedback controller of Assignment A (question 2.5)
%     M.F    feedforward of Assignment A (question 2.4), designed for P0
%     M.d, M.n, M.t, M.Ts   the DEB records (d in V, n in um, Ts = 30 us)
%     M.root folder of 'claude assignment B'
%
%   C1 and F are copied from 'Assignment A/question 2.5/q25_with_F24.m'.
%   No flaw was found in that design, so nothing was changed (all
%   requirements are rechecked in question 1.3, see margins_msd2.m).

    here   = fileparts(mfilename('fullpath'));
    M.root = fileparts(here);
    data   = fullfile(M.root, 'data');

    %% Plant (exact delay, no Pade)
    S    = load(fullfile(data, 'MSD2026_Plant_tf.mat'));
    M.P  = zpk(S.G);
    M.tau = totaldelay(M.P);
    M.P0 = M.P;  M.P0.InputDelay = 0;

    %% Controllers of Assignment A
    s = tf('s');
    M.notch = @(fz,zz,fp,zp) zpk((s^2/(2*pi*fz)^2 + 2*zz*s/(2*pi*fz) + 1) / ...
                                 (s^2/(2*pi*fp)^2 + 2*zp*s/(2*pi*fp) + 1));
    N2   = M.notch(2144, 0.02, 2144, 0.3);             % notch on the 2144 Hz resonance
    M.C1 = 2600/s * M.notch(490, 0.1, 3000, 0.3) * N2; % integrator + 490 Hz notch + 2144 Hz notch

    K0 = dcgain(M.P0);  w0 = 2*pi*490;  z0 = 0.1;  fLP = 3000;
    M.F = zpk((1/K0) * (s^2/w0^2 + 2*z0*s/w0 + 1) / (s/(2*pi*fLP) + 1)^2);
    M.K0 = K0;  M.fLP = fLP;

    %% DEB records
    D = load(fullfile(data, 'MSD2026_Signals_for_DEB.mat'));
    M.d  = D.d(:);   M.n = D.n(:);
    M.Ts = 30e-6;    M.fs = 1/M.Ts;
    M.t  = (0:numel(M.d)-1)' * M.Ts;
end
