function [t, r, rd, rdd] = minJerkRef(Tmove, height, tStart, tEnd, dt)
%MINJERKREF  Smooth 0 -> height point-to-point reference ("minimum-jerk" profile).
%   r(t) = height * (10 x^3 - 15 x^4 + 6 x^5),  x = (t - tStart)/Tmove, clipped to [0, 1]
%   It starts and ends with zero velocity AND zero acceleration, so it does
%   not kick the resonance as hard as a step does.
%   Peak velocity     = 1.875 * height / Tmove
%   Peak acceleration = 5.774 * height / Tmove^2
t   = (0:dt:tEnd)';
x   = min(max((t - tStart)/Tmove, 0), 1);
r   = height * (10*x.^3 - 15*x.^4 + 6*x.^5);
rd  = height/Tmove   * (30*x.^2 - 60*x.^3 + 30*x.^4) .* (x > 0 & x < 1);
rdd = height/Tmove^2 * (60*x - 180*x.^2 + 120*x.^3)  .* (x > 0 & x < 1);
end
