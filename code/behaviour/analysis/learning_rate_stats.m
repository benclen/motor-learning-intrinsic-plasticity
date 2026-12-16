%% learning_rate_stats.m - Learning rate: within-block slopes and slope ANOVA
% Paper: Results ("To quantify the rate of learning ..."), Methods (Training
% performance); the slopes are the learning rate in Fig. 2c, Fig. 4, ED3 and Tables
% S6-S8 (slope_mean).
%
%   1. Per participant, an OLS line fitted to the epoch means of each practice block:
%      P1 includes the baseline epoch as epoch 0 (6 points), P2 and P3 use their five
%      epochs. slope_mean, the mean of the three, is the primary learning rate.
%   2. One-way RM-ANOVA on the slopes across P1-P3 (non-learners excluded)
%
% Input:   results/behaviour/data/epoched_data.mat
% Output:  results/behaviour/data/learning_dynamics.mat (learning_dynamics_scores, all
%          participants), learning_dynamics.csv
%          results/behaviour/stats/learning_rate_stats.mat (slope_anova, slope_anova_n)

if ~exist('cfg', 'var'), config; end

fprintf('\nLearning Dynamics Extraction\n');
fprintf('============================\n');

%% Load data
load(fullfile(cfg.dirs.results.behaviour.data, 'epoched_data.mat'), 'epoched_data');

subjects = unique(epoched_data.SubjectID);
n_subj = length(subjects);
fprintf('Subjects: %d\n\n', n_subj);

%% Define practice blocks
practice_blocks = {'practice1', 'practice2', 'practice3'};

%% 1. Per-subject within-block slopes (fitlm)
slope_P1 = NaN(n_subj, 1);
slope_P2 = NaN(n_subj, 1);
slope_P3 = NaN(n_subj, 1);

for s = 1:n_subj
    subj = subjects{s};
    subj_epochs = epoched_data(strcmp(epoched_data.SubjectID, subj), :);

    for b = 1:3
        block_mask = strcmp(subj_epochs.BlockType, practice_blocks{b});
        block_means = subj_epochs.Mean_PeakAccel_ms2(block_mask);

        if b == 1
            % P1: baseline epoch as epoch 0, then the five P1 epochs
            bl_mask = strcmp(subj_epochs.BlockType, 'baseline');
            bl_val  = subj_epochs.Mean_PeakAccel_ms2(bl_mask);
            if isempty(bl_val) || isnan(bl_val)
                continue;
            end
            y = [bl_val; block_means(:)];
            x = (0:length(block_means))';
        else
            y = block_means(:);
            x = (1:length(y))';
        end

        if length(y) < 3, continue; end

        mdl = fitlm(x, y);

        switch b
            case 1, slope_P1(s) = mdl.Coefficients.Estimate(2);
            case 2, slope_P2(s) = mdl.Coefficients.Estimate(2);
            case 3, slope_P3(s) = mdl.Coefficients.Estimate(2);
        end
    end
end

slope_mean = mean([slope_P1, slope_P2, slope_P3], 2, 'omitnan');   % primary learning rate

%% Build output table and save (all subjects; brain-behaviour applies the exclusions)
learning_dynamics_scores = table(subjects, slope_P1, slope_P2, slope_P3, slope_mean, ...
    'VariableNames', {'Subject', 'slope_P1', 'slope_P2', 'slope_P3', 'slope_mean'});

output_mat = fullfile(cfg.dirs.results.behaviour.data, 'learning_dynamics.mat');
save(output_mat, 'learning_dynamics_scores');
fprintf('Saved: %s\n', output_mat);

output_csv = fullfile(cfg.dirs.results.behaviour.data, 'learning_dynamics.csv');
writetable(learning_dynamics_scores, output_csv);
fprintf('Saved: %s\n\n', output_csv);

%% Restrict group summary and ANOVA to learners
keep = ~ismember(subjects, cfg.excluded_subjects);
fprintf('Group analyses exclude non-learners (%s): %d -> %d subjects\n\n', ...
    strjoin(cfg.excluded_subjects, ', '), n_subj, sum(keep));
slope_P1   = slope_P1(keep);
slope_P2   = slope_P2(keep);
slope_P3   = slope_P3(keep);
slope_mean = slope_mean(keep);

%% Display summary
fprintf('LEARNING DYNAMICS SUMMARY\n');
fprintf(string(repmat('=', 1, 50)) + '\n');
fprintf('\nSlopes (m/s^2 per epoch):\n');
fprintf('  P1 (incl. baseline): M = %6.2f, SD = %5.2f\n', mean(slope_P1, 'omitnan'), std(slope_P1, 'omitnan'));
fprintf('  P2:                  M = %6.2f, SD = %5.2f\n', mean(slope_P2, 'omitnan'), std(slope_P2, 'omitnan'));
fprintf('  P3:                  M = %6.2f, SD = %5.2f\n', mean(slope_P3, 'omitnan'), std(slope_P3, 'omitnan'));
fprintf('  Mean within-block:   M = %6.2f, SD = %5.2f\n', mean(slope_mean, 'omitnan'), std(slope_mean, 'omitnan'));

%% 2. Repeated-measures ANOVA on block slopes (P1 vs P2 vs P3)
rm_tbl = table(slope_P1, slope_P2, slope_P3, ...
    'VariableNames', {'P1', 'P2', 'P3'});
within = table(categorical({'P1';'P2';'P3'}), 'VariableNames', {'Block'});

valid_rows = all(~isnan([slope_P1, slope_P2, slope_P3]), 2);
rm = fitrm(rm_tbl(valid_rows, :), 'P1-P3 ~ 1', 'WithinDesign', within);
slope_anova = ranova(rm);
slope_anova_n = sum(valid_rows);

fprintf('\nRepeated-measures ANOVA (block slope vs Block):\n');
fprintf('  n = %d subjects with complete data\n', slope_anova_n);
disp(slope_anova);
fprintf('  F(%d,%d) = %.2f, p = %.4f (GG-corrected p = %.4f)\n', ...
    slope_anova.DF(1), slope_anova.DF(2), slope_anova.F(1), slope_anova.pValue(1), slope_anova.pValueGG(1));

%% Save
save(fullfile(cfg.dirs.results.behaviour.stats, 'learning_rate_stats.mat'), 'slope_anova', 'slope_anova_n');
writetable(slope_anova, fullfile(cfg.dirs.results.behaviour.stats, 'slope_anova_results.csv'), 'WriteRowNames', true);
fprintf('\nSaved: %s\n', fullfile(cfg.dirs.results.behaviour.stats, 'learning_rate_stats.mat'));
