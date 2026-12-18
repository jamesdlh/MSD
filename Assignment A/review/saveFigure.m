function saveFigure(name)
% SAVEFIGURE  Save the current figure as a PNG with a white background in this folder.
try, theme(gcf, 'light'); catch, end      % newer MATLAB versions can be in dark mode
exportgraphics(gcf, fullfile(fileparts(mfilename('fullpath')), [name '.png']), 'Resolution', 200);
end
