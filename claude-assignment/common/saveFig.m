function saveFig(fig, name)
%SAVEFIG  Save a figure as PNG in the figures folder and close it.
P = msdPaths();
exportgraphics(fig, fullfile(P.figures, [name '.png']), 'Resolution', 150);
close(fig);
fprintf('  saved figure: figures/%s.png\n', name);
end
