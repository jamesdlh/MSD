function fig = newFig(widthCm, heightCm)
%NEWFIG  Create an invisible figure with readable fonts (>= 10 pt, as required).
if nargin < 1, widthCm = 17; end
if nargin < 2, heightCm = 11; end
fig = figure('Visible', 'off', 'Units', 'centimeters', ...
             'Position', [2 2 widthCm heightCm], 'Color', 'w');
set(fig, 'DefaultAxesFontSize', 11, 'DefaultTextFontSize', 11, ...
         'DefaultLineLineWidth', 1.2, 'DefaultAxesXGrid', 'on', ...
         'DefaultAxesYGrid', 'on', 'DefaultLegendFontSize', 10);
try, theme(fig, 'light'); catch, end   % white background also when MATLAB runs in dark mode
end
