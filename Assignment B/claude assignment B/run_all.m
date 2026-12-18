function run_all()
%RUN_ALL  Run every question of Assignment B (MATLAB R2026b, Control + Signal Processing Toolbox).
%   Each question folder gets its figures (.png) and a log with all numbers (q??_log.txt).
%   Takes a few minutes, mostly the time simulations with the exact delay.
%   Every script runs in its own workspace (they start with clearvars).
    root = fileparts(mfilename('fullpath'));
    scripts = {'question 1.1/q11_signals.m', 'question 1.2/q12_budget.m', 'question 1.3/q13_c2.m', ...
               'question 1.4/q14_triangle.m', 'question 2.1/q21_timeadvance.m', ...
               'question 2.2/q22_structures.m', 'question 2.3/q23_mismatch.m'};
    for k = 1:numel(scripts)
        fprintf('\n===== %s =====\n', scripts{k});
        runOne(fullfile(root, scripts{k}));
    end
end

function runOne(file)
    run(file);
end
