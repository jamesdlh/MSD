%% MAIN  Run the whole assignment from scratch (MSD 2026-2027, Assignment 1 Part A)
% Run this file from MATLAB (any current folder). It runs every question in
% order. Every script prints its numbers to results/qXX_log.txt and saves its
% plots to figures/qXX_*.png. Total run time: a few minutes.
% Needs: Signal Processing Toolbox + Control System Toolbox.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'common'));
scripts = {'part1/q12_signals.m', 'part1/q13_frf.m', 'part1/q14_plant_controller.m', ...
           'part1/q15_physics.m', 'part1/q16_controller.m', ...
           'part2/q21_plant.m', 'part2/q22_feedback.m', 'part2/q23_step.m', ...
           'part2/q24_feedforward.m', 'part2/q25_limits.m'};
for i = 1:numel(scripts)
    fprintf('\n################ %s ################\n', scripts{i});
    runIsolated(fullfile(here, scripts{i}));
end
fprintf('\nAll done. Figures are in figures/, numbers in results/.\n');

function runIsolated(file)
    % run a script in its own workspace, so its "clearvars" cannot clear main's variables
    run(file);
    close all;
end
