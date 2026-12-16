%% extract_peaks.m - Trial-level peak acceleration from the raw accelerometer data
% Paper: Methods (Behavioural data processing); upstream of Fig. 2 and Figs 4, ED3, ED4.
%
% For every trial: subtract the mean of the first 100 ms (baseline offset), find the
% most negative acceleration (movement deceleration), then the largest positive
% acceleration in the 700 ms before it (peak acceleration). Trials listed in
% cfg.behaviour.exclude_trials (equipment artefacts) get QualityFlag = 0 and are
% dropped at the epoching step.
%
% Input:   data/<id>/behaviour/<id>_MLTask.mat for every participant with has_behaviour = 1
% Output:  results/behaviour/data/processed_peaks.mat (resultsTable), processed_peaks.csv
%          results/behaviour/qc/trials/<id>/ trial plots, if cfg.behaviour.plot_trial_subjects
%          is not 'none'

if ~exist('cfg', 'var'), config; end

fprintf('\nPeak Detection Pipeline\n');
fprintf('=======================\n');

%% Participants with behavioural data
[~, row] = ismember(cfg.subjects, cfg.participants.participant_id);   % participants.csv row of each subject
has_behaviour = cfg.participants.has_behaviour(row) == 1;
available_subjects = cfg.subjects(has_behaviour);
n_subjects = numel(available_subjects);

fprintf('Found %d subject files: %s\n\n', n_subjects, strjoin(available_subjects, ', '));

%% Determine which subjects to plot (trial-level raw data)
if ischar(cfg.behaviour.plot_trial_subjects) || isstring(cfg.behaviour.plot_trial_subjects)
    flag = char(cfg.behaviour.plot_trial_subjects);
    if strcmpi(flag, 'all')
        subjects_to_plot = available_subjects;
    elseif strcmpi(flag, 'none')
        subjects_to_plot = {};
    else
        error('cfg.behaviour.plot_trial_subjects must be ''all'', ''none'', or a cell array of subject IDs.');
    end
elseif iscell(cfg.behaviour.plot_trial_subjects)
    subjects_to_plot = cfg.behaviour.plot_trial_subjects;
else
    error('cfg.behaviour.plot_trial_subjects must be ''all'', ''none'', or a cell array of subject IDs.');
end

if isempty(subjects_to_plot)
    fprintf('Trial-level plotting: disabled\n\n');
else
    fprintf('Trial-level plotting: %s\n\n', strjoin(subjects_to_plot, ', '));
end

%% Process each subject
results = [];

for subj = 1:n_subjects

    filename = fullfile(cfg.dirs.data, available_subjects{subj}, 'behaviour', ...
        [available_subjects{subj} '_MLTask.mat']);
    fprintf('Processing %s...\n', filename);

    data = load(filename);
    calibData = data.calibData;
    fs = data.fs;
    blockLabels = data.blockLabels;
    subjectID = data.subjectID;
    n_trials = size(calibData, 1);

    if ~strcmp(subjectID, available_subjects{subj})
        error('%s contains subjectID %s.', filename, subjectID);
    end

    plot_trials_for_subject = any(strcmp(subjectID, subjects_to_plot));

    if plot_trials_for_subject
        subject_fig_dir = fullfile(cfg.dirs.qc.behaviour, 'trials', subjectID);
        if ~exist(subject_fig_dir, 'dir'), mkdir(subject_fig_dir); end
        fprintf('  Processing %d trials (with plotting)...', n_trials);
    else
        fprintf('  Processing %d trials (no plotting)...', n_trials);
    end

    for trial = 1:n_trials

        trial_data = squeeze(calibData(trial, :, 1));   % x (abduction) axis, in g

        [corrected_data, baseline_offset] = utils.preprocess_trials(trial_data, fs, cfg.behaviour.baseline_window);

        [pos_peak, pos_peak_time, neg_peak, neg_peak_time] = ...
            utils.detect_peaks(corrected_data, fs, cfg.behaviour.peak_search_window);

        % blockLabels: 0 = baseline, 1-3 = practice, 4 = 1 h retention, 5-6 = 24 h
        block_type = blockLabels(trial) + 1;
        block_name = cfg.behaviour.block_names{block_type};
        block_code = cfg.behaviour.block_codes{block_type};

        % Trial number within its block (20 baseline, 3 x 100 practice, 3 x 20 retention)
        if block_type == 1
            block_trial_num = trial;
        elseif block_type >= 2 && block_type <= 4
            block_trial_num = trial - 20 - (block_type - 2) * 100;
        elseif block_type == 5
            block_trial_num = trial - 320;
        elseif block_type == 6
            block_trial_num = trial - 340;
        else
            block_trial_num = trial - 360;
        end

        if plot_trials_for_subject
            plots.plot_trials(corrected_data, fs, pos_peak, pos_peak_time, ...
                       neg_peak, neg_peak_time, subjectID, trial, ...
                       block_code, subject_fig_dir, cfg.behaviour.gravity);
        end

        trial_results.SubjectID = subjectID;
        trial_results.TrialNumber = trial;
        trial_results.BlockType = block_name;
        trial_results.BlockTrialNumber = block_trial_num;
        trial_results.PeakAccel_ms2 = pos_peak * cfg.behaviour.gravity;
        trial_results.PeakTime_s = pos_peak_time;
        trial_results.NegPeakAccel_ms2 = neg_peak * cfg.behaviour.gravity;
        trial_results.NegPeakTime_s = neg_peak_time;
        trial_results.BaselineOffset_g = baseline_offset;

        if isfield(cfg.behaviour.exclude_trials, subjectID) && ismember(trial, cfg.behaviour.exclude_trials.(subjectID))
            trial_results.QualityFlag = 0;
        else
            trial_results.QualityFlag = 1;
        end

        if isempty(results)
            results = trial_results;
        else
            results(end+1) = trial_results; %#ok<SAGROW>
        end

        if mod(trial, 50) == 0, fprintf('.'); end
    end

    fprintf(' Done!\n');
end

%% Convert and save
resultsTable = struct2table(results);

fprintf('\nPeak detection complete: %d trials processed\n', height(resultsTable));

n_excluded = sum(resultsTable.QualityFlag == 0);
if n_excluded > 0
    fprintf('Flagged trials (QualityFlag=0): %d\n', n_excluded);
end

output_file = fullfile(cfg.dirs.results.behaviour.data, 'processed_peaks.mat');
save(output_file, 'resultsTable');
fprintf('Saved: %s\n', output_file);

csv_file = fullfile(cfg.dirs.results.behaviour.data, 'processed_peaks.csv');
writetable(resultsTable, csv_file);
fprintf('Saved: %s\n', csv_file);

clear data calibData
