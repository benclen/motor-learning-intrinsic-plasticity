%% compute_change_scores.m - Per-subject block means and change from baseline
% Paper: the 1 h and 24 h retention scores in Fig. 2c,d, Figs 4, ED4 and Table S9;
% also the non-learner definition (Results, Methods).
%
% For each participant: the mean peak acceleration of each block (mean of its epochs),
% and the change from baseline as an absolute difference (abs_*, m/s^2) and a percentage
% (pct_*). All participants are kept, with an is_non_learner flag.
%
% Non-learner: no practice block (P1-P3) and not the 1 h retention block (R1) exceeds
% baseline. This is where non-learners are identified: the list is saved as
% non_learners.csv, which config.m reads into cfg.excluded_subjects for every later
% stage. Participants without behavioural data (S13) can't be classified and are not
% excluded.
%
% Input:   results/behaviour/data/epoched_data.mat
% Output:  results/behaviour/data/behavioural_change_scores.mat (behav_change_scores),
%          behavioural_change_scores.csv, non_learners.csv (participant_id)

if ~exist('cfg', 'var'), config; end

fprintf('\nBehavioural Change Scores\n');
fprintf('========================\n');

%% Load epoched data
epoched_file = fullfile(cfg.dirs.results.behaviour.data, 'epoched_data.mat');
if ~exist(epoched_file, 'file')
    error('epoched_data.mat not found. Run epoch_trials first.');
end
load(epoched_file, 'epoched_data');

%% Compute change scores
all_subjects = unique(epoched_data.SubjectID);

block_defs = struct(...
    'baseline',       'baseline', ...
    'practice1',      'practice1', ...
    'practice2',      'practice2', ...
    'practice3',      'practice3', ...
    'retention1',     'retention1', ...
    'retention24_f',  'retention24_f', ...
    'retention24_nf', 'retention24_nf');

behav_rows = {};
row_idx = 0;

for s = 1:length(all_subjects)
    subj = all_subjects{s};
    subj_data = epoched_data(strcmp(epoched_data.SubjectID, subj), :);

    bl_accel = mean(subj_data.Mean_PeakAccel_ms2( ...
        strcmp(subj_data.BlockType, block_defs.baseline)), 'omitnan');
    if isempty(bl_accel) || isnan(bl_accel)
        fprintf('  WARNING: %s missing baseline, skipping.\n', subj);
        continue;
    end

    p1_accel = mean(subj_data.Mean_PeakAccel_ms2( ...
        strcmp(subj_data.BlockType, block_defs.practice1)), 'omitnan');
    p2_accel = mean(subj_data.Mean_PeakAccel_ms2( ...
        strcmp(subj_data.BlockType, block_defs.practice2)), 'omitnan');
    p3_accel = mean(subj_data.Mean_PeakAccel_ms2( ...
        strcmp(subj_data.BlockType, block_defs.practice3)), 'omitnan');

    % Retention blocks may be missing (24 h subsample only): NaN if absent
    r1_vals = subj_data.Mean_PeakAccel_ms2( ...
        strcmp(subj_data.BlockType, block_defs.retention1));
    r1_accel = conditional_mean(r1_vals);

    r24f_vals = subj_data.Mean_PeakAccel_ms2( ...
        strcmp(subj_data.BlockType, block_defs.retention24_f));
    r24f_accel = conditional_mean(r24f_vals);

    r24nf_vals = subj_data.Mean_PeakAccel_ms2( ...
        strcmp(subj_data.BlockType, block_defs.retention24_nf));
    r24nf_accel = conditional_mean(r24nf_vals);

    abs_p1    = p1_accel    - bl_accel;
    abs_p2    = p2_accel    - bl_accel;
    abs_p3    = p3_accel    - bl_accel;
    abs_r1    = r1_accel    - bl_accel;
    abs_r24f  = r24f_accel  - bl_accel;
    abs_r24nf = r24nf_accel - bl_accel;

    pct_p1    = (p1_accel    - bl_accel) / bl_accel * 100;
    pct_p2    = (p2_accel    - bl_accel) / bl_accel * 100;
    pct_p3    = (p3_accel    - bl_accel) / bl_accel * 100;
    pct_r1    = (r1_accel    - bl_accel) / bl_accel * 100;
    pct_r24f  = (r24f_accel  - bl_accel) / bl_accel * 100;
    pct_r24nf = (r24nf_accel - bl_accel) / bl_accel * 100;

    row_idx = row_idx + 1;
    behav_rows{row_idx} = {subj, bl_accel, p1_accel, p2_accel, p3_accel, r1_accel, r24f_accel, r24nf_accel, ...
                           abs_p1, pct_p1, abs_p2, pct_p2, abs_p3, pct_p3, abs_r1, pct_r1, ...
                           abs_r24f, pct_r24f, abs_r24nf, pct_r24nf}; %#ok<SAGROW>
end

behav_change_scores = cell2table(vertcat(behav_rows{:}), ...
    'VariableNames', {'Subject', 'BL_Accel', 'P1_Accel', 'P2_Accel', 'P3_Accel', 'R1_Accel', 'R24F_Accel', 'R24NF_Accel', ...
                      'abs_P1', 'pct_P1', 'abs_P2', 'pct_P2', 'abs_P3', 'pct_P3', 'abs_R1', 'pct_R1', ...
                      'abs_R24F', 'pct_R24F', 'abs_R24NF', 'pct_R24NF'});

%% Classify non-learners
% Non-learner: no practice block (P1-P3) and not 1-h retention (R1) exceeds
% baseline. 24-h blocks are not used (subsample only).
session_blocks = behav_change_scores{:, {'P1_Accel', 'P2_Accel', 'P3_Accel', 'R1_Accel'}};
behav_change_scores.is_non_learner = all(session_blocks <= behav_change_scores.BL_Accel, 2);

non_learners = sort(behav_change_scores.Subject(behav_change_scores.is_non_learner));
fprintf('Non-learners: %s\n', strjoin(non_learners, ', '));

% Save the list for every later stage (config.m reads it), and update cfg now so the
% rest of this run uses it too
nl_file = fullfile(cfg.dirs.results.behaviour.data, 'non_learners.csv');
writetable(table(non_learners, 'VariableNames', {'participant_id'}), nl_file);
cfg.excluded_subjects = non_learners(:)';
fprintf('Saved: %s\n', nl_file);

%% Save
output_file = fullfile(cfg.dirs.results.behaviour.data, 'behavioural_change_scores.mat');
save(output_file, 'behav_change_scores');
fprintf('Change scores: %d subjects\n', height(behav_change_scores));
fprintf('Saved: %s\n', output_file);

csv_file = fullfile(cfg.dirs.results.behaviour.data, 'behavioural_change_scores.csv');
writetable(behav_change_scores, csv_file);
fprintf('Saved: %s\n', csv_file);

function val = conditional_mean(vals)
    if isempty(vals)
        val = NaN;
    else
        val = mean(vals, 'omitnan');
    end
end
