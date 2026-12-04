function P = msdPaths()
%MSDPATHS  Return the folders used by every script, and put "common" on the path.
%   P.root    = the claude-assignment folder
%   P.data    = where the given .mat/.csv files are
%   P.figures = where every plot is saved (PNG)
%   P.results = where numbers (.mat and .txt) are saved
here   = fileparts(mfilename('fullpath'));   % .../claude-assignment/common
P.root = fileparts(here);
P.data    = fullfile(P.root, 'data');
P.figures = fullfile(P.root, 'figures');
P.results = fullfile(P.root, 'results');
addpath(here);
if ~exist(P.figures, 'dir'), mkdir(P.figures); end
if ~exist(P.results, 'dir'), mkdir(P.results); end
end
