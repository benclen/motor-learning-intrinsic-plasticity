%% epoch_trials.m - Average trial-level peaks into 20-trial epochs
% Paper: Methods (Behavioural data processing); the epochs plotted in Fig. 2a and used
% by every behavioural analysis.
%
% Flagged trials (QualityFlag = 0) are dropped. Baseline and each retention block give
% one epoch (20 trials); each practice block gives five epochs of 20 trials, binned by
% trial number within the block so an excluded trial leaves its epoch one trial short.
%
% Input:   results/behaviour/data/processed_peaks.mat
% Output:  results/behaviour/data/epoched_data.mat, epoched_data.csv
%          results/behaviour/qc/learning-curves/ per-subject raw and epoched learning
%          curves, if cfg.behaviour.run_qc_plots

if ~exist('cfg', 'var'), config; end

fprintf('\nEpoching Pipeline\n');
fprintf('=================\n');

%% Load processed peaks
peaks_file = fullfile(cfg.dirs.results.behaviour.data, 'processed_peaks.mat');
if ~exist(peaks_file, 'file')
    error('processed_peaks.mat not found. Run extract_peaks first.');
end
load(peaks_file, 'resultsTable');

%% Filter excluded trials
n_excluded = sum(resultsTable.QualityFlag == 0);
if n_excluded > 0
    fprintf('Excluding %d flagged trials from downstream analysis.\n', n_excluded);
    resultsTable_clean = resultsTable(resultsTable.QualityFlag == 1, :);
else
    resultsTable_clean = resultsTable;
end

%% Per-subject learning curves (QC)
if cfg.behaviour.run_qc_plots
    fprintf('Generating per-subject learning curves...\n');
    raw_dir     = fullfile(cfg.dirs.qc.behaviour, 'learning-curves', 'raw');
    epoched_dir = fullfile(cfg.dirs.qc.behaviour, 'learning-curves', 'epoched');
    if ~exist(raw_dir, 'dir'), mkdir(raw_dir); end
    if ~exist(epoched_dir, 'dir'), mkdir(epoched_dir); end

    subjects = unique(resultsTable_clean.SubjectID);
    for i = 1:length(subjects)
        fprintf('  %s...', subjects{i});
        plots.plot_learning_curves(resultsTable_clean, subjects{i}, raw_dir, epoched_dir, cfg);
        fprintf(' Done!\n');
    end
end

%% Extract epoched data
fprintf('Extracting epoched data...\n');
epoched_data = utils.extract_epoched_data(resultsTable_clean, cfg);

%% Save
epoched_mat_file = fullfile(cfg.dirs.results.behaviour.data, 'epoched_data.mat');
save(epoched_mat_file, 'epoched_data');
fprintf('Saved: %s\n', epoched_mat_file);

epoched_csv_file = fullfile(cfg.dirs.results.behaviour.data, 'epoched_data.csv');
writetable(epoched_data, epoched_csv_file);
fprintf('Saved: %s\n', epoched_csv_file);

fprintf('Epoching complete: %d epochs, %d subjects\n', ...
    height(epoched_data), length(unique(epoched_data.SubjectID)));
