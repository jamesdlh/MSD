function [y, u] = simLoop(C, P, r, ff, n, dt)
% SIMLOOP  Simulate the feedback loop step by step, without feedback() or lsim().
%   C, P : controller and plant (P contains the input delay)
%   r    : reference,  ff : feedforward signal,  n : sensor noise (same length)
%   dt   : time step [s]
%   y    : measured position (with noise),  u : input of the plant
%
% The loop does exactly what the real system does at every time step:
%   1. measure y      2. e = r - y      3. u = C*e + ff
%   4. the plant receives the u of 220 us ago (the delay)
nd = round(totaldelay(P) / dt);          % delay in number of time steps
P.InputDelay = 0;                        % the delay is done by hand below
p = c2d(ss(P), dt);   c = c2d(ss(C), dt);% update rules for one time step
xp = zeros(size(p.A,1), 1);  xc = zeros(size(c.A,1), 1);
N = numel(r);  y = zeros(N,1);  u = zeros(N,1);
for k = 1:N
    y(k) = p.C*xp + n(k);                % 1. measure
    e    = r(k) - y(k);                  % 2. error
    u(k) = c.C*xc + c.D*e + ff(k);       % 3. feedback + feedforward
    if k > nd, uDelayed = u(k-nd); else, uDelayed = 0; end   % 4. delay
    xp = p.A*xp + p.B*uDelayed;          % plant moves one step
    xc = c.A*xc + c.B*e;                 % controller moves one step
end
end
