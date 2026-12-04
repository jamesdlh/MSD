function N = notchFilter(fz, zz, fp, zp)
%NOTCHFILTER  (Skewed) notch filter with unit DC gain.
%            s^2/wz^2 + 2*zz*s/wz + 1
%   N(s) = -----------------------------      wz = 2*pi*fz,  wp = 2*pi*fp
%            s^2/wp^2 + 2*zp*s/wp + 1
%   fz = fp  : ordinary notch (dip at fz, gain 1 far below and far above)
%   fp > fz  : skewed notch (less phase lag below fz, but the gain above
%              fp is (fp/fz)^2 higher -> more high-frequency gain / noise)
s  = tf('s');
wz = 2*pi*fz;  wp = 2*pi*fp;
N  = zpk((s^2/wz^2 + 2*zz*s/wz + 1) / (s^2/wp^2 + 2*zp*s/wp + 1));
end
