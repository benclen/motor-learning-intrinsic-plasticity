%% build_dataset.m - Merge neurophysiology and behaviour change scores
% Paper: upstream of all brain-behaviour results (Fig. 4, Ext. Data Figs 3-4,
%        Supplementary Tables S6-S9).
%
% Builds one table, correlation_data, with one row per participant x muscle:
%   SDTC / rheobase   BASELINE (mean PRE1, PRE2), POST (mean POST1-3), absolute and
%                     percent change (abs_SDTC, abs_Rheobase, ...)
%   MEP amplitude     raw POST - BASELINE change in mV, for the pulse-width-averaged
%                     composite (abs_MEP_pooled) and each pulse width (abs_MEP_PW30 ...
%                     abs_MEP_PW120). Taken from mep_stats (never recomputed here) so the
%                     values match the MEP group analysis exactly.
%   Behaviour         every column of behavioural_change_scores (abs_R1, abs_R24F,
%                     abs_R24NF, ...) plus the learning rate slope_mean
% Non-learners (cfg.excluded_subjects) are excluded. Only participants with both TMS
% and behavioural data are kept (inner join), so N = 34 (S13 has no behaviour file).
%
% Input:   results/tms/data/SDTC_table.mat, results/tms/data/mep_subject_tables.mat,
%          results/behaviour/data/behavioural_change_scores.mat, learning_dynamics.mat
% Output:  results/brain_behaviour/data/correlation_data.mat (and .csv)

if ~exist('cfg', 'var'), config; end

fprintf('\n=== Building brain-behaviour dataset ===\n');

muscles = cfg.muscles;

%% ========== NEUROPHYSIOLOGY: SDTC & Rheobase ==========
fprintf('\n--- Loading SDTC data ---\n');
temp = load(fullfile(cfg.dirs.results.tms.data, 'SDTC_table.mat'));
SDTC_raw = temp.SDTC_table;
fprintf('SDTC_table loaded: %d rows\n', height(SDTC_raw));

% Apply exclusions
SDTC_raw = SDTC_raw(~ismember(SDTC_raw.Subject, cfg.excluded_subjects), :);
fprintf('After exclusions: %d rows\n', height(SDTC_raw));

% Ensure Block is string
if iscategorical(SDTC_raw.Block)
    SDTC_raw.Block = string(SDTC_raw.Block);
end

% Compute BASELINE (mean of PRE1 + PRE2) and POST (mean of POST1-3) per Subject-Muscle
fprintf('Computing BASELINE from PRE1+PRE2...\n');
subjects_sdtc = unique(SDTC_raw.Subject);

neuro_rows = {};
row_idx = 0;

for s = 1:length(subjects_sdtc)
    subj = subjects_sdtc{s};
    for m = 1:length(muscles)
        muscle = muscles{m};
        mask_subj_muscle = strcmp(SDTC_raw.Subject, subj) & strcmp(SDTC_raw.Muscle, muscle);

        % Baseline: mean of PRE1 and PRE2
        bl_mask = mask_subj_muscle & ismember(SDTC_raw.Block, cfg.tms.baseline_blocks);
        bl_data = SDTC_raw(bl_mask, :);

        if height(bl_data) < 2
            fprintf('  WARNING: %s %s missing baseline blocks, skipping.\n', subj, muscle);
            continue;
        end

        bl_sdtc = mean(bl_data.SDTC, 'omitnan');
        bl_rheo = mean(bl_data.Rheobase, 'omitnan');

        % Pooled POST: mean of POST1, POST2, POST3
        post_mask = mask_subj_muscle & ismember(SDTC_raw.Block, cfg.tms.post_blocks);
        post_data = SDTC_raw(post_mask, :);

        if height(post_data) == 0
            fprintf('  WARNING: %s %s missing POST blocks, skipping.\n', subj, muscle);
            continue;
        end

        post_sdtc = mean(post_data.SDTC, 'omitnan');
        post_rheo = mean(post_data.Rheobase, 'omitnan');

        % Absolute change
        abs_sdtc = post_sdtc - bl_sdtc;
        abs_rheo = post_rheo - bl_rheo;

        % Percent change
        pct_sdtc = (post_sdtc - bl_sdtc) / bl_sdtc * 100;
        pct_rheo = (post_rheo - bl_rheo) / bl_rheo * 100;

        row_idx = row_idx + 1;
        neuro_rows{row_idx} = {subj, muscle, bl_sdtc, post_sdtc, abs_sdtc, pct_sdtc, ...
                               bl_rheo, post_rheo, abs_rheo, pct_rheo}; %#ok<SAGROW>
    end
end

% Build neurophysiology table
neuro_data = cell2table(vertcat(neuro_rows{:}), ...
    'VariableNames', {'Subject', 'Muscle', 'BL_SDTC', 'POST_SDTC', 'abs_SDTC', 'pct_SDTC', ...
                      'BL_Rheobase', 'POST_Rheobase', 'abs_Rheobase', 'pct_Rheobase'});
fprintf('Neurophysiology table: %d rows (%d subjects x %d muscles)\n', ...
    height(neuro_data), length(unique(neuro_data.Subject)), length(muscles));

%% ========== MEP AMPLITUDE (pulse-width-pooled + per PW) ==========
% Loaded from mep_stats so the correlations use exactly the same composite as the MEP
% group analysis: mean log10 amplitude per intensity x PW cell (suprathreshold only,
% high-BG trials removed), equal-weight mean across cells, BASELINE formed in log
% space, back-transformed to mV (geometric mean). Change scores are raw (un-normalised)
% POST - BASELINE in mV, as for SDTC and Rheobase. Grand-mean normalisation is a
% per-muscle constant, so it would not change Spearman ranks anyway.
fprintf('\n--- Loading MEP subject tables (mep_stats) ---\n');
temp = load(fullfile(cfg.dirs.results.tms.data, 'mep_subject_tables.mat'));
MEP_pooled = standardiseKeys(temp.MEP_pooled);
MEP_perPW  = standardiseKeys(temp.MEP_summary);
fprintf('MEP_pooled: %d rows, MEP_summary (per PW): %d rows\n', height(MEP_pooled), height(MEP_perPW));

% Apply exclusions
MEP_pooled = MEP_pooled(~ismember(MEP_pooled.Subject, cfg.excluded_subjects), :);
MEP_perPW  = MEP_perPW(~ismember(MEP_perPW.Subject, cfg.excluded_subjects), :);

% One row per Subject-Muscle
mep_wide = unique(MEP_pooled(:, {'Subject', 'Muscle'}), 'rows');
mep_wide = mep_wide(ismember(mep_wide.Muscle, muscles), :);

% Pulse-width-averaged composite (primary MEP measure): column abs_MEP_pooled
mep_wide = addMEPChangeColumn(mep_wide, MEP_pooled, 'abs_MEP_pooled', cfg.tms.post_blocks);

% Per pulse width (sensitivity analyses, Tables S7-S8): abs_MEP_PW30 ... abs_MEP_PW120
mep_pws = cfg.bb.mep_pulse_widths;
for pw_i = 1:length(mep_pws)
    pw = mep_pws(pw_i);
    mep_wide = addMEPChangeColumn(mep_wide, MEP_perPW(MEP_perPW.PulseWidth == pw, :), ...
        sprintf('abs_MEP_PW%d', pw), cfg.tms.post_blocks);
end

fprintf('MEP wide table: %d rows\n', height(mep_wide));
fprintf('  abs_MEP_pooled: %d valid values\n', sum(~isnan(mep_wide.abs_MEP_pooled)));
for pw_i = 1:length(mep_pws)
    col = sprintf('abs_MEP_PW%d', mep_pws(pw_i));
    fprintf('  %s: %d valid values\n', col, sum(~isnan(mep_wide.(col))));
end

%% ========== BEHAVIOUR: Peak Acceleration ==========
% Pre-computed change scores from the behaviour pipeline (compute_change_scores)
fprintf('\n--- Loading behavioural change scores ---\n');
temp = load(fullfile(cfg.dirs.results.behaviour.data, 'behavioural_change_scores.mat'));
behav_data = temp.behav_change_scores;
fprintf('Loaded: %d subjects\n', height(behav_data));

% Apply exclusions
behav_data = behav_data(~ismember(behav_data.Subject, cfg.excluded_subjects), :);
fprintf('After exclusions: %d subjects\n', height(behav_data));

%% ========== MERGE ==========
fprintf('\n--- Merging datasets ---\n');

% Check subject overlap
neuro_subjects = unique(neuro_data.Subject);
behav_subjects = unique(behav_data.Subject);
common_subjects = intersect(neuro_subjects, behav_subjects);
neuro_only = setdiff(neuro_subjects, behav_subjects);
behav_only = setdiff(behav_subjects, neuro_subjects);

if ~isempty(neuro_only)
    fprintf('  Subjects in neuro only (no behaviour): %s\n', strjoin(neuro_only, ', '));
end
if ~isempty(behav_only)
    fprintf('  Subjects in behaviour only (no neuro): %s\n', strjoin(behav_only, ', '));
end

% Inner join on Subject (neuro + MEP + behaviour)
correlation_data = innerjoin(neuro_data, behav_data, 'Keys', 'Subject');
correlation_data = innerjoin(correlation_data, mep_wide, 'Keys', {'Subject', 'Muscle'});

fprintf('Merged table: %d rows (%d subjects x %d muscles)\n', ...
    height(correlation_data), length(common_subjects), length(muscles));
fprintf('Subjects included: %s\n', strjoin(common_subjects, ', '));

%% ========== BEHAVIOUR: Learning rate ==========
% learning_dynamics has one row per subject; correlation_data one row per
% subject x muscle, so each subject's slope is copied to both muscle rows.
% slope_mean = mean within-block slope (primary learning rate; Fig. 4, Table S6A)
temp = load(fullfile(cfg.dirs.results.behaviour.data, 'learning_dynamics.mat'));
learning_dynamics_scores = temp.learning_dynamics_scores;
fprintf('\nLearning dynamics loaded: %d subjects\n', height(learning_dynamics_scores));

dynamics_vars = {'slope_mean'};
for v = 1:length(dynamics_vars)
    correlation_data.(dynamics_vars{v}) = NaN(height(correlation_data), 1);
end

for i = 1:height(correlation_data)
    subj = correlation_data.Subject{i};
    dyn_idx = strcmp(learning_dynamics_scores.Subject, subj);
    if any(dyn_idx)
        for v = 1:length(dynamics_vars)
            correlation_data.(dynamics_vars{v})(i) = learning_dynamics_scores.(dynamics_vars{v})(dyn_idx);
        end
    end
end
fprintf('Merged learning dynamics for %d/%d rows\n', sum(~isnan(correlation_data.slope_mean)), height(correlation_data));

%% ========== SAVE ==========
output_file = fullfile(cfg.dirs.results.brain_behaviour.data, 'correlation_data.mat');
save(output_file, 'correlation_data');
fprintf('\nCorrelation data saved to: %s\n', output_file);

% Also save as CSV for inspection
csv_file = fullfile(cfg.dirs.results.brain_behaviour.data, 'correlation_data.csv');
writetable(correlation_data, csv_file);
fprintf('CSV saved to: %s\n', csv_file);

%% ========== SUMMARY ==========
fprintf('\n--- Data Summary ---\n');
for m = 1:length(muscles)
    muscle = muscles{m};
    mdata = correlation_data(strcmp(correlation_data.Muscle, muscle), :);
    fprintf('\n  %s (N=%d):\n', muscle, height(mdata));
    fprintf('    SDTC abs change:     %.1f +/- %.1f us\n', mean(mdata.abs_SDTC, 'omitnan'), std(mdata.abs_SDTC, 'omitnan'));
    fprintf('    SDTC %% change:      %.1f +/- %.1f%%\n', mean(mdata.pct_SDTC, 'omitnan'), std(mdata.pct_SDTC, 'omitnan'));
    fprintf('    Rheobase abs change: %.1f +/- %.1f\n', mean(mdata.abs_Rheobase, 'omitnan'), std(mdata.abs_Rheobase, 'omitnan'));
    fprintf('    Rheobase %% change:  %.1f +/- %.1f%%\n', mean(mdata.pct_Rheobase, 'omitnan'), std(mdata.pct_Rheobase, 'omitnan'));
    fprintf('    Mean slope:         %.2f +/- %.2f m/s2/epoch\n', mean(mdata.slope_mean, 'omitnan'), std(mdata.slope_mean, 'omitnan'));
    fprintf('    R1 abs change:      %.1f +/- %.1f m/s2\n', mean(mdata.abs_R1, 'omitnan'), std(mdata.abs_R1, 'omitnan'));
    fprintf('    R24F abs change:    %.1f +/- %.1f m/s2\n', mean(mdata.abs_R24F, 'omitnan'), std(mdata.abs_R24F, 'omitnan'));
    fprintf('    R24NF abs change:   %.1f +/- %.1f m/s2\n', mean(mdata.abs_R24NF, 'omitnan'), std(mdata.abs_R24NF, 'omitnan'));
    fprintf('    MEP pooled abs change:    %.3f +/- %.3f mV\n', mean(mdata.abs_MEP_pooled, 'omitnan'), std(mdata.abs_MEP_pooled, 'omitnan'));
    for pw_i = 1:length(mep_pws)
        pw_col = sprintf('abs_MEP_PW%d', mep_pws(pw_i));
        fprintf('    MEP %s abs change: %.3f +/- %.3f mV\n', pw_col, mean(mdata.(pw_col), 'omitnan'), std(mdata.(pw_col), 'omitnan'));
    end
end

%% ========== LOCAL FUNCTIONS ==========

function tbl = standardiseKeys(tbl)
%STANDARDISEKEYS Ensure Subject, Muscle, Block are cellstr (for strcmp / innerjoin)
    key_cols = {'Subject', 'Muscle', 'Block'};
    for k = 1:length(key_cols)
        col = key_cols{k};
        if ~iscellstr(tbl.(col))
            tbl.(col) = cellstr(tbl.(col));
        end
    end
end

function wide = addMEPChangeColumn(wide, amp_table, col_name, post_blocks)
%ADDMEPCHANGECOLUMN Add a raw MEP change score (mV) to a Subject-Muscle table
%   <col_name> = mean(POST1..3) - BASELINE   (collapsed POST, as utils.collapsePostBlocks)
%   amp_table must hold one MEPamp row per Subject x Muscle x Block.
    n = height(wide);
    pooled_vals = NaN(n, 1);

    for r = 1:n
        mask = strcmp(amp_table.Subject, wide.Subject{r}) & strcmp(amp_table.Muscle, wide.Muscle{r});
        bl = amp_table.MEPamp(mask & strcmp(amp_table.Block, 'BASELINE'));
        if numel(bl) ~= 1 || isnan(bl), continue; end

        post = NaN(1, length(post_blocks));
        for b = 1:length(post_blocks)
            v = amp_table.MEPamp(mask & strcmp(amp_table.Block, post_blocks{b}));
            if numel(v) == 1, post(b) = v; end
        end

        if any(~isnan(post))
            pooled_vals(r) = mean(post, 'omitnan') - bl;
        end
    end

    wide.(col_name) = pooled_vals;
end
