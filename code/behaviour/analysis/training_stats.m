%% training_stats.m - Performance across training (epoch ANOVA and post-hoc tests)
% Paper: Results ("Motor performance improved substantially ..."), Fig. 2a.
%
%   1. One-way RM-ANOVA on epoch mean peak acceleration across the baseline epoch and
%      the 15 practice epochs: F(15,495), eta^2
%   2. Paired t-tests of every practice epoch against baseline, Holm-corrected
%      ("all P < 0.001" in Fig. 2a)
%   3. Size of the improvement: the last practice epoch (P3-5) against baseline, as the
%      change in group means (the "90%" in Results) and the range across participants
%      (the "-23% to 453%" in Results)
%
% Non-learners (cfg.excluded_subjects) are excluded: N = 34.
%
% Input:   results/behaviour/data/epoched_data.mat
% Output:  results/behaviour/stats/training_stats.mat (anova_results, pairwise_results,
%          improvement), epoch_anova_results.csv, epoch_pairwise_results.csv

if ~exist('cfg', 'var'), config; end

fprintf('\nPeak X-Acceleration Analysis\n');
fprintf('============================\n');

%% Load epoched data, exclude non-learners
load(fullfile(cfg.dirs.results.behaviour.data, 'epoched_data.mat'), 'epoched_data');
epoched_data = epoched_data(~ismember(epoched_data.SubjectID, cfg.excluded_subjects), :);
fprintf('Excluding non-learners: %s\n', strjoin(cfg.excluded_subjects, ', '));

n_subjects = length(unique(epoched_data.SubjectID));
fprintf('Loaded: %d subjects\n\n', n_subjects);

%% 1-2. Epoch comparisons vs baseline
fprintf('\n' + string(repmat('=', 1, 50)) + '\n');
fprintf('STATISTICAL ANALYSIS: EPOCH COMPARISONS\n');
fprintf(string(repmat('=', 1, 50)) + '\n');

[anova_results, pairwise_results] = stats.block_comparisons(epoched_data, cfg.dirs.results.behaviour.stats);

fprintf('\nSUMMARY OF FINDINGS:\n');
fprintf('--------------------\n');

if anova_results.p < 0.001
    p_text = 'p < 0.001';
else
    p_text = sprintf('p = %.3f', anova_results.p);
end

fprintf('RM-ANOVA: F(%d,%d) = %.2f, %s, eta^2 = %.3f\n', ...
    anova_results.df_num, anova_results.df_den, ...
    anova_results.F, p_text, anova_results.eta_squared);

if anova_results.p < 0.05
    fprintf('-> Significant main effect of epoch\n');
    sig_comps = pairwise_results(pairwise_results.sig_holm == 1, :);
    if height(sig_comps) > 0
        fprintf('\nSignificant pairwise comparisons (Holm-corrected):\n');
        for i = 1:height(sig_comps)
            r = sig_comps(i, :);
            fprintf('  %s: t(%d) = %.2f, p_holm = %.4f, d = %.2f (n=%d)\n', ...
                r.comparison{1}, r.df, r.t_stat, r.p_holm, r.cohens_d, r.n);
        end
    end
    fprintf('\n%d/%d comparisons significant after Holm correction\n', ...
        height(sig_comps), height(pairwise_results));
else
    fprintf('-> No significant main effect of epoch\n');
end

%% 3. Improvement from baseline to the last practice epoch (P3-5)
subjects = unique(epoched_data.SubjectID);
bl_vals   = NaN(numel(subjects), 1);
last_vals = NaN(numel(subjects), 1);
for s = 1:numel(subjects)
    subj_rows = strcmp(epoched_data.SubjectID, subjects{s});
    bl_vals(s)   = epoched_data.Mean_PeakAccel_ms2(subj_rows & strcmp(epoched_data.EpochLabel, 'B'));
    last_vals(s) = epoched_data.Mean_PeakAccel_ms2(subj_rows & strcmp(epoched_data.EpochLabel, 'P3-5'));
end
subject_pct = (last_vals - bl_vals) ./ bl_vals * 100;

improvement = struct();
improvement.subjects        = subjects;
improvement.baseline_mean   = mean(bl_vals);
improvement.last_epoch_mean = mean(last_vals);
improvement.group_pct       = (mean(last_vals) / mean(bl_vals) - 1) * 100;   % change in group means
improvement.subject_pct     = subject_pct;                                  % per participant
improvement.subject_pct_min = min(subject_pct);
improvement.subject_pct_max = max(subject_pct);

fprintf('\nImprovement, baseline -> last practice epoch (P3-5):\n');
fprintf('  Group means: %.1f -> %.1f m/s^2 (%+.1f%%)\n', ...
    improvement.baseline_mean, improvement.last_epoch_mean, improvement.group_pct);
fprintf('  Participants: %.1f%% to %.1f%%\n', improvement.subject_pct_min, improvement.subject_pct_max);

%% Save
save(fullfile(cfg.dirs.results.behaviour.stats, 'training_stats.mat'), ...
    'anova_results', 'pairwise_results', 'improvement');
fprintf('\nSaved: %s\n', fullfile(cfg.dirs.results.behaviour.stats, 'training_stats.mat'));
