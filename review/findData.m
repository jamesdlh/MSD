function file = findData(name)
% FINDDATA  Look for a data file of the assignment in the usual places.
% Used by all review scripts, so they also work on a teammate's computer.
% If the file is not found: put it in this review folder.
here   = fileparts(mfilename('fullpath'));
places = {here, fullfile(here, '..'), fullfile(here, '..', '..'), ...
          fullfile(here, '..', 'claude-assignment', 'data')};
for i = 1:numel(places)
    file = fullfile(places{i}, name);
    if isfile(file), return; end
end
error('Cannot find %s. Copy it into the review folder.', name);
end
