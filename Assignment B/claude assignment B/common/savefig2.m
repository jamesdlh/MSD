function savefig2(fig, file)
%SAVEFIG2  Save a figure as a 200 dpi PNG and close it.
    exportgraphics(fig, file, 'Resolution', 200);
    close(fig);
end
