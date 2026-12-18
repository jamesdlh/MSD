function r = mjref(t, h, Tm, t0)
%MJREF  Minimum-jerk point-to-point reference: 0 -> h in Tm seconds, starting at t0.
%   r(t) = h*(10x^3 - 15x^4 + 6x^5), x = (t - t0)/Tm clipped to [0, 1].
%   Smooth up to the acceleration, so F (which differentiates twice) stays bounded.
%   Because r is a formula, r(t + tau) - the time-advanced reference - is known exactly.
    x = min(max((t - t0)/Tm, 0), 1);
    r = h*(10*x.^3 - 15*x.^4 + 6*x.^5);
end
