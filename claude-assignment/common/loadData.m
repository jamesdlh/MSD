function S = loadData()
%LOADDATA  Load the closed-loop measurement of Part 1.
%   S.r  reference          [V]
%   S.e  error  (= r - y)   [V]
%   S.u  controller output  [V]  (amplifier input)
%   S.y  measured position  [V]  (capacitive sensor)
%   S.Ts sample time = 30 us, S.fs = 1/Ts, S.t = time vector [s]
P  = msdPaths();
L  = load(fullfile(P.data, 'MSD2026_Signals_for_CLSysID.mat'));
S.r = L.r(:);  S.e = L.e(:);  S.u = L.u(:);  S.y = L.y(:);
S.Ts = 30e-6;                 % given in the assignment
S.fs = 1/S.Ts;                % = 33 333 Hz
S.N  = numel(S.r);
S.t  = (0:S.N-1)' * S.Ts;
end
