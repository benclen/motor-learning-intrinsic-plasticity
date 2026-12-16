%% sdtc_rheobase_stats.m - Training effects on SDTC and rheobase
% Paper: Results "Training-induced changes in intrinsic excitability", Fig. 3a-d,
%        Supplementary Tables S1-S2.
%
% Normalisation: each value divided by the group-mean BASELINE (mean of PRE1 and
% PRE2) for that muscle (norm_*), so the baseline group mean is 1. POST = mean of
% POST1-3.
%
%   1. Baseline stability: PRE1 vs PRE2 paired t-tests (raw values)
%   2. Primary (Table S1/S2 Panel A):
%        2x2 RM-ANOVA Time (BASELINE, POST) x Muscle; paired t-test per muscle
%        2x4 RM-ANOVA Time (BASELINE, POST1-3) x Muscle
%        (plus each POST block vs BASELINE, Holm-corrected; not reported in the paper)
%   3. Sensitivity, PRE2 as the only baseline (Panel B): 2x2 and 2x4 ANOVAs
%   4. Sensitivity, MAD outlier exclusion (Panel C): participants whose change
%      exceeds 3.5x scaled MAD in either muscle or measure are excluded, the rest
%      re-normalised, and the 2x2 and 2x4 ANOVAs repeated
%   5. Summary: baseline descriptives and within-subject % change (median used as
%      the model target, see model_targets.m)
%
% Input:   results/tms/data/SDTC_table.mat
% Output:  results/tms/stats/sdtc_stats.mat       (sdtcStats: all statistics above)
%          results/tms/data/sdtc_analysis.mat    (SDTC_norm, SDTC_collapsed: tables for figures)

if ~exist('cfg', 'var'), config; end

fprintf('\n=== SDTC and rheobase statistics ===\n');

%% Load and exclude non-learners
load(fullfile(cfg.dirs.results.tms.data, 'SDTC_table.mat'), 'SDTC_table');
SDTC_table = SDTC_table(~ismember(SDTC_table.Subject, cfg.excluded_subjects), :);
if iscategorical(SDTC_table.Block), SDTC_table.Block = string(SDTC_table.Block); end
fprintf('Analysing %d participants\n', numel(unique(SDTC_table.Subject)));

muscles = cfg.muscles;
measures = {'SDTC', 'Rheobase'};
sdtcStats = struct();

%% BASELINE block, % change and grand-mean normalisation
% pct_*  : each participant relative to their own BASELINE (used for the summary only)
% norm_* : relative to the group-mean BASELINE per muscle (used for all statistics)
SDTC_table = utils.computeBaselineAverage(SDTC_table, {'PRE1', 'PRE2'}, 'BASELINE', true);
if iscategorical(SDTC_table.Block), SDTC_table.Block = string(SDTC_table.Block); end
SDTC_table = utils.CalculateRelativeChanges(SDTC_table, {'Subject', 'Muscle'}, measures, {'BASELINE'});
SDTC_table = utils.NormalizeToGroupBaseline(SDTC_table, measures, {'BASELINE'});

% BASELINE + POST1-3 (drop PRE1, PRE2), normalised again on this subset
SDTC_baseline = SDTC_table(~ismember(SDTC_table.Block, {'PRE1', 'PRE2'}), :);
SDTC_baseline = utils.NormalizeToGroupBaseline(SDTC_baseline, measures, {'BASELINE'});

% Collapsed: BASELINE and POST (mean of POST1-3) per participant x muscle
SDTC_collapsed = utils.collapsePostBlocks(SDTC_baseline, muscles, 'BASELINE');

%% 1. Baseline stability: PRE1 vs PRE2 (raw values)
fprintf('\n--- Baseline stability: PRE1 vs PRE2 ---\n');
SDTC_PRE = SDTC_table(ismember(SDTC_table.Block, {'PRE1', 'PRE2'}), :);
for mi = 1:numel(measures)
    measure = measures{mi};
    for m = 1:numel(muscles)
        muscle = muscles{m};
        [pre1, pre2] = pairedValues(SDTC_PRE, muscle, measure, 'PRE1', 'PRE2');
        valid = ~isnan(pre1) & ~isnan(pre2);
        [~, p, ci, st] = ttest(pre1(valid), pre2(valid));
        d = mean(pre1(valid) - pre2(valid)) / std(pre1(valid) - pre2(valid));
        sdtcStats.(measure).BaselineStability.(muscle) = struct('t', st.tstat, 'df', st.df, ...
            'p', p, 'CohenD', d, 'CI', ci', 'N', sum(valid), ...
            'PRE1_mean', mean(pre1(valid)), 'PRE2_mean', mean(pre2(valid)));
        fprintf('  %s %s: t(%d) = %.3f, p = %.4f, d = %.3f\n', measure, muscle, st.df, st.tstat, p, d);
    end
end

%% Baseline descriptives (BASELINE = mean of PRE1 and PRE2, raw units)
SDTC_BL = SDTC_table(strcmp(SDTC_table.Block, 'BASELINE'), :);
for mi = 1:numel(measures)
    measure = measures{mi};
    for m = 1:numel(muscles)
        muscle = muscles{m};
        vals = SDTC_BL.(measure)(strcmp(SDTC_BL.Muscle, muscle));
        vals = vals(~isnan(vals));
        sdtcStats.(measure).BaselineDescriptives.(muscle) = struct( ...
            'N', numel(vals), 'Mean', mean(vals), 'SEM', std(vals)/sqrt(numel(vals)), 'SD', std(vals), ...
            'Median', median(vals), 'IQR', iqr(vals), 'Min', min(vals), 'Max', max(vals));
    end
end

%% 2. Primary analyses (BASELINE = mean of PRE1 and PRE2)
fprintf('\n--- Primary: 2x4 RM-ANOVA (BASELINE, POST1-3) x Muscle ---\n');
for mi = 1:numel(measures)
    measure = measures{mi};
    fprintf('\n  norm_%s:\n', measure);
    sdtcStats.(measure).Normalized.ANOVA = stats.twRMAnova(SDTC_baseline, cfg, {'Block', 'Muscle'}, ['norm_' measure], 'suppressPostHoc', true);
end

% Not reported in the paper; kept so the time course can be inspected
fprintf('\n--- Each POST block vs BASELINE, paired t-tests (Holm within muscle) ---\n');
for mi = 1:numel(measures)
    measure = measures{mi};
    for m = 1:numel(muscles)
        sdtcStats.(measure).Normalized.ttest.(muscles{m}) = ...
            postVsBaselineTests(SDTC_baseline, muscles{m}, ['norm_' measure], {'POST1', 'POST2', 'POST3'});
    end
end

fprintf('\n--- Primary: paired t-tests, BASELINE vs POST (norm_) ---\n');
for m = 1:numel(muscles)
    muscle = muscles{m};
    for mi = 1:numel(measures)
        measure = measures{mi};
        [bl, post] = pairedValues(SDTC_collapsed, muscle, ['norm_' measure], 'BASELINE', 'POST');
        valid = ~isnan(bl) & ~isnan(post);
        [~, p, ci, st] = ttest(bl(valid), post(valid));
        d = mean(post(valid) - bl(valid)) / std(post(valid) - bl(valid));
        sdtcStats.(measure).([muscle '_Collapsed']).PairedT = struct( ...
            't', st.tstat, 'df', st.df, 'p', p, 'CohenD', d, 'CI', ci', ...
            'N', sum(valid), 'BL_mean', mean(bl(valid)), 'POST_mean', mean(post(valid)));
        fprintf('  %s %s: %+.1f%%, t(%d) = %.3f, p = %.4f, d = %.3f\n', measure, muscle, ...
            100*(mean(post(valid)) - mean(bl(valid))), st.df, st.tstat, p, d);
    end
end

fprintf('\n--- Primary: 2x2 RM-ANOVA (BASELINE, POST) x Muscle ---\n');
for mi = 1:numel(measures)
    measure = measures{mi};
    fprintf('\n  norm_%s:\n', measure);
    sdtcStats.(measure).Collapsed_Interaction_Norm.ANOVA = stats.twRMAnova(SDTC_collapsed, cfg, {'Block', 'Muscle'}, ['norm_' measure], 'suppressPostHoc', true);
end

%% 3. Sensitivity: PRE2 as the only baseline
fprintf('\n--- Sensitivity: PRE2-referenced ---\n');
SDTC_pre2post = SDTC_table(ismember(SDTC_table.Block, {'PRE2', 'POST1', 'POST2', 'POST3'}), :);
SDTC_pre2post = utils.NormalizeToGroupBaseline(SDTC_pre2post, measures, {'PRE2'});
SDTC_pre2post_coll = utils.collapsePostBlocks(SDTC_pre2post, muscles, 'PRE2');
SDTC_pre2post_coll = utils.NormalizeToGroupBaseline(SDTC_pre2post_coll, measures, {'PRE2'});

for mi = 1:numel(measures)
    measure = measures{mi};
    fprintf('\n  norm_%s, 2x4:\n', measure);
    sdtcStats.(measure).Normalized_PRE2.ANOVA = stats.twRMAnova(SDTC_pre2post, cfg, {'Block', 'Muscle'}, ['norm_' measure], 'suppressPostHoc', true);
    fprintf('\n  norm_%s, 2x2:\n', measure);
    sdtcStats.(measure).Collapsed_Interaction_Norm_PRE2.ANOVA = stats.twRMAnova(SDTC_pre2post_coll, cfg, {'Block', 'Muscle'}, ['norm_' measure], 'suppressPostHoc', true);
end

%% 4. Sensitivity: MAD outlier exclusion
% Change score = norm POST - norm BASELINE. Flag |change - median| > 3.5 x scaled MAD
% (MAD x 1.4826) for any measure x muscle; flagged participants are excluded entirely.
fprintf('\n--- MAD outlier screening (3.5 x scaled MAD) ---\n');
MAD_threshold = 3.5;
mad_outliers = {};
mad_results = struct();
subjects_mad = unique(SDTC_collapsed.Subject);

for mi = 1:numel(measures)
    measure = measures{mi};
    for m = 1:numel(muscles)
        muscle = muscles{m};
        [bl, post] = pairedValues(SDTC_collapsed, muscle, ['norm_' measure], 'BASELINE', 'POST', subjects_mad);
        subj_change = post - bl;

        valid = ~isnan(subj_change);
        med_change = median(subj_change(valid));
        mad_scaled = median(abs(subj_change(valid) - med_change)) * 1.4826;
        flagged = valid & abs(subj_change - med_change) > MAD_threshold * mad_scaled;

        if any(flagged)
            fprintf('  %s %s flagged: %s\n', measure, muscle, strjoin(subjects_mad(flagged), ', '));
            mad_outliers = union(mad_outliers, subjects_mad(flagged));
        end
        mad_results.(measure).(muscle) = table(subjects_mad, subj_change, flagged, ...
            repmat(med_change, numel(subjects_mad), 1), repmat(mad_scaled, numel(subjects_mad), 1), ...
            'VariableNames', {'Subject', 'Change', 'Flagged', 'Median', 'MAD_scaled'});
    end
end
sdtcStats.MAD_screening = mad_results;
sdtcStats.MAD_outliers = mad_outliers;
fprintf('  Excluded for sensitivity analysis: %s\n', strjoin(mad_outliers, ', '));

% Re-normalise the reduced sample to its own grand-mean baseline
SDTC_baseline_sens = SDTC_baseline(~ismember(SDTC_baseline.Subject, mad_outliers), :);
SDTC_baseline_sens = utils.NormalizeToGroupBaseline(SDTC_baseline_sens, measures, {'BASELINE'});
SDTC_collapsed_sens = SDTC_collapsed(~ismember(SDTC_collapsed.Subject, mad_outliers), :);
SDTC_collapsed_sens = utils.NormalizeToGroupBaseline(SDTC_collapsed_sens, measures, {'BASELINE'});

for mi = 1:numel(measures)
    measure = measures{mi};
    fprintf('\n  [MAD sensitivity] norm_%s, 2x4:\n', measure);
    sdtcStats.sensitivity.(measure).Normalized.ANOVA = stats.twRMAnova(SDTC_baseline_sens, cfg, {'Block', 'Muscle'}, ['norm_' measure], 'suppressPostHoc', true);
    fprintf('\n  [MAD sensitivity] norm_%s, 2x2:\n', measure);
    sdtcStats.sensitivity.(measure).Collapsed_Interaction_Norm.ANOVA = stats.twRMAnova(SDTC_collapsed_sens, cfg, {'Block', 'Muscle'}, ['norm_' measure], 'suppressPostHoc', true);
end

%% 5. Summary: baseline descriptives + within-subject % change (POST vs BASELINE)
fprintf('\n--- Summary ---\n');
for mi = 1:numel(measures)
    measure = measures{mi};
    for m = 1:numel(muscles)
        muscle = muscles{m};
        bl = sdtcStats.(measure).BaselineDescriptives.(muscle);
        pct_vals = SDTC_collapsed.(['pct_' measure])(strcmp(SDTC_collapsed.Muscle, muscle) & ...
                                                     strcmp(SDTC_collapsed.Block, 'POST'));
        pct_vals = pct_vals(~isnan(pct_vals));
        q = prctile(pct_vals, [25 75]);
        sdtcStats.Summary.(measure).(muscle) = struct( ...
            'BL_Mean', bl.Mean, 'BL_SD', bl.SD, 'BL_Min', bl.Min, 'BL_Max', bl.Max, 'BL_N', bl.N, ...
            'PctChange_Median', median(pct_vals), 'PctChange_Q25', q(1), 'PctChange_Q75', q(2), ...
            'PctChange_Min', min(pct_vals), 'PctChange_Max', max(pct_vals), 'PctChange_N', numel(pct_vals));
        fprintf('  %s %s: baseline mean %.2f (range %.2f-%.2f); within-subject change median %+.1f%%\n', ...
            measure, muscle, bl.Mean, bl.Min, bl.Max, median(pct_vals));
    end
end

%% Save
SDTC_norm = SDTC_table;   % all blocks with BASELINE, pct_ and norm_ columns
save(fullfile(cfg.dirs.results.tms.stats, 'sdtc_stats.mat'), 'sdtcStats');
save(fullfile(cfg.dirs.results.tms.data, 'sdtc_analysis.mat'), 'SDTC_norm', 'SDTC_collapsed');
fprintf('\nSaved sdtc_stats.mat and sdtc_analysis.mat\n');
fprintf('=== SDTC and rheobase statistics complete ===\n');

%% ========== LOCAL FUNCTIONS ==========

function [vals_a, vals_b] = pairedValues(data, muscle, valueCol, blockA, blockB, subjects)
    %PAIREDVALUES Per-participant values for two blocks of one muscle (NaN if missing)
    if nargin < 6
        subjects = unique(data.Subject(strcmp(data.Muscle, muscle)));
    end
    vals_a = NaN(numel(subjects), 1);
    vals_b = NaN(numel(subjects), 1);
    for s = 1:numel(subjects)
        idx = strcmp(data.Muscle, muscle) & strcmp(data.Subject, subjects{s});
        a = data.(valueCol)(idx & strcmp(data.Block, blockA));
        b = data.(valueCol)(idx & strcmp(data.Block, blockB));
        if ~isempty(a), vals_a(s) = a(1); end
        if ~isempty(b), vals_b(s) = b(1); end
    end
end

function tbl = postVsBaselineTests(data, muscle, valueCol, postBlocks)
    %POSTVSBASELINETESTS Paired t-test of each POST block vs BASELINE, Holm-corrected
    n = numel(postBlocks);
    [p_raw, tStat, df, Mean_BL, Mean_POST, Mean_diff, SD_diff, CohenD] = deal(NaN(1, n));
    for b = 1:n
        [bl, post] = pairedValues(data, muscle, valueCol, 'BASELINE', postBlocks{b});
        valid = ~isnan(bl) & ~isnan(post);
        if sum(valid) < 2, continue; end
        diffs = post(valid) - bl(valid);
        [~, p, ~, st] = ttest(diffs);
        p_raw(b) = p; tStat(b) = st.tstat; df(b) = st.df;
        Mean_BL(b) = mean(bl(valid)); Mean_POST(b) = mean(post(valid));
        Mean_diff(b) = mean(diffs); SD_diff(b) = std(diffs); CohenD(b) = mean(diffs) / std(diffs);
    end
    p_holm = stats.holmBonferroni(p_raw);
    tbl = table(postBlocks', Mean_BL', Mean_POST', Mean_diff', SD_diff', tStat', df', p_raw', p_holm', CohenD', ...
        'VariableNames', {'Block', 'Mean_BL', 'Mean_POST', 'Mean_diff', 'SD_diff', 'tStat', 'df', 'p_raw', 'p_holm', 'CohenD'});
end
