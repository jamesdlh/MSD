function [P, info] = loadPlant()
%LOADPLANT  Load the Part 2 design plant, including its input delay.
%   P is returned in zero-pole-gain (zpk) form. The polynomial (tf) form has
%   coefficients up to 1e70, which is numerically fragile; zpk is not.
%   The input delay (220 us) is kept EXACT inside the model (P.InputDelay),
%   so bode/margin/nyquist/step in MATLAB all use the exact delay.
pth = msdPaths();
L   = load(fullfile(pth.data, 'MSD2026_Plant_tf.mat'));
fn  = fieldnames(L);
Ptf = L.(fn{1});                       % the variable stored in the file
% Cross-check against the CSV version of the same plant
C   = readmatrix(fullfile(pth.data, 'MSD2026_Plant_Coefficients.csv'));
num = C(:,2)';  den = C(:,3)';    % rows are s^8 ... s^0 (descending powers)
num = num(find(num,1):end);         % drop the leading zero coefficients
Pcsv = tf(num, den, 'InputDelay', C(1,4));
P   = zpk(Ptf);
info.tfFromMat  = Ptf;
info.tfFromCsv  = Pcsv;
info.delay      = totaldelay(Ptf);
info.Ts         = Ptf.Ts;
w = 2*pi*logspace(0, 4, 400);
info.maxRelDiffMatVsCsv = max(abs(squeeze(freqresp(Ptf,w)) - squeeze(freqresp(Pcsv,w))) ...
                          ./ abs(squeeze(freqresp(Ptf,w))));
end
