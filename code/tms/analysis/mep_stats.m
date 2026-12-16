%% mep_stats.m - Training effects on MEP amplitude
% Paper: Results "Training-induced changes in MEP amplitude", Fig. 3e-f,
%        Supplementary Tables S4-S5.
%
% MEP amplitude = suprathreshold trials only (110%, 120% of preliminary RMT and MAX;
% high-background trials excluded), aggregated with equal weighting at every level:
%   1. mean log10 amplitude within each intensity x pulse-width cell
%   2. equal-weight mean over the 12 cells (pulse-width-averaged MEP) or over the
%      3 intensity cells of one pulse width (per-PW MEP)
%   3. BASELINE = mean of PRE1 and PRE2, formed in log space
%   4. back-transform to mV (a geometric mean)
%   5. divide by the group-mean BASELINE per muscle (norm_MEPamp), as for SDTC/rheobase
%
% Statistics:
%   Pulse-width-averaged MEP (Table S4 A-B):
%     2x2 RM-ANOVA Time (BASELINE, POST) x Muscle; paired t-test per muscle
%     2x4 RM-ANOVA Time (BASELINE, POST1-3) x Muscle
%     (plus each POST block vs BASELINE, Holm-corrected; not reported in the paper)
%   Per pulse width (Table S4 C): Time x Muscle x PulseWidth RM-ANOVA, and paired
%     t-tests of each POST block vs BASELINE per muscle and pulse width (Holm)
%   MAD sensitivity (Table S5): participants whose change exceeds 3.5x scaled MAD
%     in either muscle are excluded, the rest re-normalised, 2x2 and 2x4 repeated
%
% Input:   results/tms/data/MEP_table.mat
% Output:  results/tms/stats/mep_stats.mat            (mepStats)
%          results/tms/data/mep_subject_tables.mat   (MEP_pooled, MEP_summary: per participant x
%                                                muscle x block amplitudes, used by figures
%                                                and brain-behaviour; MEP_pooled_coll:
%                                                BASELINE vs collapsed POST, for Fig. 3e)

if ~exist('cfg', 'var'), config; end

fprintf('\n=== MEP amplitude statistics ===\n');

%% Load, exclude non-learners and high-background trials
load(fullfile(cfg.dirs.results.tms.data, 'MEP_table.mat'), 'MEP_table');
MEP_table = MEP_table(~ismember(MEP_table.Subject, cfg.excluded_subjects), :);
MEP_table = MEP_table(~MEP_table.HighBG, :);
fprintf('Analysing %d participants\n', numel(unique(MEP_table.Subject)));

mepStats = struct();
muscles = {'ADM', 'APB'};
post_blocks = {'POST1', 'POST2', 'POST3'};
anova_blocks = {'BASELINE', 'POST1', 'POST2', 'POST3'};

%% Suprathreshold trials only (110%, 120%, MAX)
MEP_all = MEP_table;
if iscategorical(MEP_all.Block), MEP_all.Block = string(MEP_all.Block); end
supra = {'110', '120', 'MAX'};
is_supra = false(height(MEP_all), 1);
MEP_all.Intensity = repmat({''}, height(MEP_all), 1);
for si = 1:numel(supra)
    hit = endsWith(MEP_all.TrialType, ['-' supra{si}]);   % TrialType e.g. 'PW90-110'
    is_supra = is_supra | hit;
    MEP_all.Intensity(hit) = supra(si);
end
MEP_all = MEP_all(is_supra, :);
MEP_all = MEP_all(~isnan(MEP_all.MEPAmplitude) & MEP_all.MEPAmplitude > 0, :);
MEP_all.MEPlog10 = log10(MEP_all.MEPAmplitude);
fprintf('Suprathreshold trials: %d\n', height(MEP_all));

pulse_widths = sort(unique(MEP_all.PulseWidth));
subjects = unique(MEP_all.Subject);

%% Steps 1-2: cell means, then equal-weight means over cells
MEP_cells = groupsummary(MEP_all, {'Subject', 'Muscle', 'Block', 'PulseWidth', 'Intensity'}, 'mean', 'MEPlog10');
MEP_cells.Properties.VariableNames{'mean_MEPlog10'} = 'MEPamp_log';

MEP_pooled  = equalWeightMean(MEP_cells, {'Subject', 'Muscle', 'Block'});                 % all 12 cells
MEP_summary = equalWeightMean(MEP_cells, {'Subject', 'Muscle', 'Block', 'PulseWidth'});   % 3 cells per PW
MEP_pooled.nCells = [];
MEP_summary.nCells = [];

%% Steps 3-4: BASELINE in log space, back-transform to mV
MEP_pooled  = utils.computeBaselineAverage(MEP_pooled,  {'PRE1', 'PRE2'}, 'BASELINE', true, {'Subject', 'Muscle'});
MEP_summary = utils.computeBaselineAverage(MEP_summary, {'PRE1', 'PRE2'}, 'BASELINE', true, {'Subject', 'Muscle', 'PulseWidth'});
MEP_pooled.Block  = cellstr(MEP_pooled.Block);
MEP_summary.Block = cellstr(MEP_summary.Block);
MEP_pooled.MEPamp  = 10 .^ MEP_pooled.MEPamp_log;
MEP_summary.MEPamp = 10 .^ MEP_summary.MEPamp_log;

%% Step 5: grand-mean normalisation (per muscle; per muscle x PW for per-PW values)
MEP_pooled  = utils.NormalizeToGroupBaseline(MEP_pooled,  {'MEPamp'}, {'BASELINE'}, {'Muscle'});
MEP_summary = utils.NormalizeToGroupBaseline(MEP_summary, {'MEPamp'}, {'BASELINE'}, {'Muscle', 'PulseWidth'});

MEP_pooled_anova  = MEP_pooled(ismember(MEP_pooled.Block, anova_blocks), :);
MEP_summary_anova = MEP_summary(ismember(MEP_summary.Block, anova_blocks), :);
MEP_pooled_coll   = utils.collapsePostBlocks(MEP_pooled_anova, muscles, 'BASELINE');

%% MAD outlier screening (pulse-width-averaged change scores)
fprintf('\n--- MAD outlier screening (3.5 x scaled MAD) ---\n');
MAD_threshold = 3.5;
mad_outliers = {};
mad_results = struct();
for m = 1:numel(muscles)
    [bl, post] = pairedValues(MEP_pooled_coll, subjects, muscles{m}, 'norm_MEPamp', 'BASELINE', 'POST');
    subj_change = post - bl;
    valid = ~isnan(subj_change);
    med_change = median(subj_change(valid));
    mad_scaled = median(abs(subj_change(valid) - med_change)) * 1.4826;
    flagged = valid & abs(subj_change - med_change) > MAD_threshold * mad_scaled;
    if any(flagged)
        fprintf('  %s flagged: %s\n', muscles{m}, strjoin(subjects(flagged), ', '));
        mad_outliers = union(mad_outliers, subjects(flagged));
    end
    mad_results.(muscles{m}) = table(subjects, subj_change, flagged, ...
        repmat(med_change, numel(subjects), 1), repmat(mad_scaled, numel(subjects), 1), ...
        'VariableNames', {'Subject', 'Change', 'Flagged', 'Median', 'MAD_scaled'});
end
mepStats.MAD_screening = mad_results;
mepStats.MAD_outliers = mad_outliers;

%% Primary: pulse-width-averaged MEP
fprintf('\n--- Primary: 2x2 RM-ANOVA (BASELINE, POST) x Muscle ---\n');
mepStats.Pooled.ANOVA_2x2 = stats.twRMAnova(MEP_pooled_coll, cfg, {'Block', 'Muscle'}, 'norm_MEPamp', 'suppressPostHoc', true);

fprintf('\n--- Primary: 2x4 RM-ANOVA (BASELINE, POST1-3) x Muscle ---\n');
mepStats.Pooled.ANOVA_2x4 = stats.twRMAnova(MEP_pooled_anova, cfg, {'Block', 'Muscle'}, 'norm_MEPamp', 'suppressPostHoc', true);

fprintf('\n--- Primary: paired t-tests, BASELINE vs POST ---\n');
for m = 1:numel(muscles)
    mepStats.Pooled.([muscles{m} '_Collapsed']).PairedT = ...
        collapsedPairedTest(MEP_pooled_coll, subjects, muscles{m}, 'norm_MEPamp');
end

% Not reported in the paper; kept so the time course can be inspected
fprintf('\n--- Each POST block vs BASELINE (Holm within muscle) ---\n');
for m = 1:numel(muscles)
    mepStats.Pooled.ttest.(muscles{m}) = ...
        pairedPostTests(MEP_pooled_anova, subjects, muscles{m}, 'norm_MEPamp', post_blocks);
end

%% Per pulse width
fprintf('\n--- Per pulse width: 3-way RM-ANOVA Time x Muscle x PulseWidth ---\n');
mepStats.PerPW.ANOVA_3way = stats.threeWayRMAnova(MEP_summary_anova, cfg, {'Block', 'Muscle', 'PulseWidth'}, 'norm_MEPamp', 'suppressPostHoc', true);

fprintf('\n--- Per pulse width: each POST vs BASELINE (Holm within muscle) ---\n');
for pw = pulse_widths'
    pw_label = sprintf('PW%d', pw);
    pw_data = MEP_summary_anova(MEP_summary_anova.PulseWidth == pw, :);
    fprintf('\n  %s:', pw_label);
    for m = 1:numel(muscles)
        mepStats.PerPW.ttest.(pw_label).(muscles{m}) = ...
            pairedPostTests(pw_data, subjects, muscles{m}, 'norm_MEPamp', post_blocks);
    end
end

%% MAD sensitivity: pulse-width-averaged MEP without flagged participants
fprintf('\n--- MAD sensitivity (excluding %s) ---\n', strjoin(mad_outliers, ', '));
sens_subjects = setdiff(subjects, mad_outliers, 'stable');
MEP_pooled_sens = MEP_pooled(~ismember(MEP_pooled.Subject, mad_outliers), :);
MEP_pooled_sens = utils.NormalizeToGroupBaseline(MEP_pooled_sens, {'MEPamp'}, {'BASELINE'}, {'Muscle'});
MEP_pooled_sens_anova = MEP_pooled_sens(ismember(MEP_pooled_sens.Block, anova_blocks), :);
MEP_pooled_sens_coll  = utils.collapsePostBlocks(MEP_pooled_sens_anova, muscles, 'BASELINE');

mepStats.sensitivity.Pooled.ANOVA_2x2 = stats.twRMAnova(MEP_pooled_sens_coll, cfg, {'Block', 'Muscle'}, 'norm_MEPamp', 'suppressPostHoc', true);
mepStats.sensitivity.Pooled.ANOVA_2x4 = stats.twRMAnova(MEP_pooled_sens_anova, cfg, {'Block', 'Muscle'}, 'norm_MEPamp', 'suppressPostHoc', true);
for m = 1:numel(muscles)
    mepStats.sensitivity.Pooled.([muscles{m} '_Collapsed']).PairedT = ...
        collapsedPairedTest(MEP_pooled_sens_coll, sens_subjects, muscles{m}, 'norm_MEPamp');
end

%% Save
save(fullfile(cfg.dirs.results.tms.stats, 'mep_stats.mat'), 'mepStats');
% Per participant x muscle x block amplitudes (geometric means, mV, and norm_MEPamp).
% Brain-behaviour reads these so it uses exactly the same composite.
% MEP_pooled_coll (BASELINE and collapsed POST per participant x muscle) is for Fig. 3e.
save(fullfile(cfg.dirs.results.tms.data, 'mep_subject_tables.mat'), 'MEP_pooled', 'MEP_summary', 'MEP_pooled_coll');
fprintf('\nSaved mep_stats.mat and mep_subject_tables.mat\n');
fprintf('=== MEP amplitude statistics complete ===\n');

%% ========== LOCAL FUNCTIONS ==========

function out = equalWeightMean(cellTable, groupCols)
    %EQUALWEIGHTMEAN Mean of cell-level log amplitudes, each cell weighted equally
    out = groupsummary(cellTable, groupCols, 'mean', 'MEPamp_log');
    out.Properties.VariableNames{'mean_MEPamp_log'} = 'MEPamp_log';
    out.Properties.VariableNames{'GroupCount'} = 'nCells';
end

function [vals_a, vals_b] = pairedValues(data, subjects, muscle, valueCol, blockA, blockB)
    %PAIREDVALUES Per-participant values for two blocks of one muscle (NaN if missing)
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

function result = collapsedPairedTest(data, subjects, muscle, valueCol)
    %COLLAPSEDPAIREDTEST Paired t-test of POST vs BASELINE for one muscle
    [bl, post] = pairedValues(data, subjects, muscle, valueCol, 'BASELINE', 'POST');
    valid = ~isnan(bl) & ~isnan(post);
    diffs = post(valid) - bl(valid);
    [~, p, ci, st] = ttest(diffs);
    d = mean(diffs) / std(diffs);
    pct = 100 * mean(diffs) / mean(bl(valid));
    fprintf('  %s: %+.1f%%, t(%d) = %.2f, p = %.4f, d = %.2f\n', muscle, pct, st.df, st.tstat, p, d);
    result = struct('t', st.tstat, 'df', st.df, 'p', p, 'CohenD', d, 'CI', ci', ...
        'N', sum(valid), 'BL_mean', mean(bl(valid)), 'POST_mean', mean(post(valid)), ...
        'Mean_diff', mean(diffs), 'SD_diff', std(diffs), 'Pct_change', pct);
end

function tbl = pairedPostTests(data, subjects, muscle, valueCol, postBlocks)
    %PAIREDPOSTTESTS Paired t-test of each POST block vs BASELINE, Holm-corrected
    n = numel(postBlocks);
    raw_p = NaN(n, 1); tstat = NaN(n, 1); df_vals = NaN(n, 1);
    mean_bl = NaN(n, 1); mean_post = NaN(n, 1); mean_diff = NaN(n, 1);
    sd_diff = NaN(n, 1); cohens_d = NaN(n, 1); pct_change = NaN(n, 1);
    for b = 1:n
        [bl, post] = pairedValues(data, subjects, muscle, valueCol, 'BASELINE', postBlocks{b});
        valid = ~isnan(bl) & ~isnan(post);
        if sum(valid) < 2, continue; end
        diffs = post(valid) - bl(valid);
        [~, p, ~, st] = ttest(diffs);
        raw_p(b) = p; tstat(b) = st.tstat; df_vals(b) = st.df;
        mean_bl(b) = mean(bl(valid)); mean_post(b) = mean(post(valid));
        mean_diff(b) = mean(diffs); sd_diff(b) = std(diffs);
        cohens_d(b) = mean(diffs) / std(diffs);
        pct_change(b) = 100 * mean(diffs) / mean(bl(valid));
    end
    adj_p = stats.holmBonferroni(raw_p);
    tbl = table(postBlocks', mean_bl, mean_post, mean_diff, pct_change, sd_diff, tstat, df_vals, raw_p, adj_p, cohens_d, ...
        'VariableNames', {'Block', 'Mean_BL', 'Mean_POST', 'Mean_diff', 'Pct_change', 'SD_diff', 'tStat', 'df', 'p_raw', 'p_holm', 'CohenD'});
end
