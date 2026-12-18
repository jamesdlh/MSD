function fig = newfig(w, h)
%NEWFIG  Invisible white figure of w x h cm, fonts >= 10 pt (assignment rule).
    fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 w h], ...
                 'Color', 'w', 'DefaultAxesFontSize', 10, 'DefaultLegendFontSize', 10, ...
                 'DefaultTextFontSize', 10);
    try, theme(fig, 'light'); catch, end
end
