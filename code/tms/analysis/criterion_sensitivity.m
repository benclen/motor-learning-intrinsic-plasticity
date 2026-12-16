%% criterion_sensitivity.m - Does the SDTC/rheobase change depend on the RMT criterion?
% Paper: Supplementary Fig. S1 and its text.
%
% RMT is defined as the intensity where the fitted IO curve crosses a response
% criterion (200 uV in the main analysis). Here RMT is recomputed from the stored
% Boltzmann fits at 50, 100, 200 and 300 uV, SDTC and rheobase are refitted at each
% criterion, and the pre-to-post change is compared across criteria:
%
%   change = norm POST - norm BASELINE, where each criterion is normalised to its
%            own group-mean BASELINE per muscle
%   Criterion (4) x Muscle (2) RM-ANOVA on the change, for SDTC and rheobase
%   (participants need complete data at every criterion and muscle)
%
% Self-check: the 200 uV refit must reproduce results/tms/data/SDTC_table exactly.
%
% Input:   results/tms/data/boltzmann_fits.mat, results/tms/data/SDTC_table.mat, waveforms
% Output:  results/tms/stats/criterion_sensitivity.mat (SDTC_criterion, SDTC_change,
%          criterionStats: ANOVAs and per criterion x muscle mean change, 95% CI, dz)

if ~exist('cfg', 'var'), config; end

fprintf('\n=== RMT criterion sensitivity ===\n');

criteria_uv      = [50 100 200 300];
criterion_labels = {'C050', 'C100', 'C200', 'C300'};
n_crit = numel(criteria_uv);

load(fullfile(cfg.dirs.results.tms.data, 'boltzmann_fits.mat'), 'boltzmann_fits');

%% Waveforms and fit options (as in fit_strength_duration)
load(cfg.tms.sdtc.waveform_file, 'ctms_wvfrm');
fs = ctms_wvfrm.fs;
pw = ctms_wvfrm.pw(:, cfg.tms.sdtc.pw_indices);
wvfrms = ctms_wvfrm.wvfrm(:, cfg.tms.sdtc.pw_indices);
target_pws = string(reshape(pw, 1, []));
num_pws = numel(target_pws);
sdtc_opts = struct('tau_m0', cfg.tms.sdtc.tau_m0, 'tau_m_lb', cfg.tms.sdtc.tau_m_lb, ...
    'tau_m_ub', cfg.tms.sdtc.tau_m_ub, 'mt_b0', cfg.tms.sdtc.mt_b0, ...
    'mt_b_lb', cfg.tms.sdtc.mt_b_lb, 'mt_b_ub', cfg.tms.sdtc.mt_b_ub, 'display', 'off');

%% Recompute RMT at each criterion and refit SDTC/rheobase
groups = unique(boltzmann_fits(:, {'Subject', 'Muscle', 'Block'}), 'rows');
n_groups = height(groups);
n_rows = n_groups * n_crit;

Subject = strings(n_rows, 1); Muscle = strings(n_rows, 1); Block = strings(n_rows, 1);
Criterion = cell(n_rows, 1); CriterionUV = NaN(n_rows, 1);
SDTC = NaN(n_rows, 1); Rheobase = NaN(n_rows, 1); resnorm = NaN(n_rows, 1); FitSuccess = false(n_rows, 1);

lo_asym = boltzmann_fits.min;   % fixed floor, log10 uV
hi_asym = boltzmann_fits.max;   % fixed ceiling, log10 uV

row = 0;
for c = 1:n_crit
    thr = log10(criteria_uv(c));
    % Invert the Boltzmann at this criterion; undefined if outside (floor, ceiling)
    arg = (hi_asym - lo_asym) ./ (thr - lo_asym) - 1;
    RMT_all = boltzmann_fits.x50 - boltzmann_fits.spread .* log(arg);
    undefined = thr <= lo_asym | thr >= hi_asym | imag(RMT_all) ~= 0;
    RMT_all = real(RMT_all);
    RMT_all(undefined) = NaN;
    fprintf('  %d uV: RMT undefined for %d of %d curves\n', criteria_uv(c), sum(undefined), numel(RMT_all));

    for i = 1:n_groups
        idx = strcmp(boltzmann_fits.Subject, groups.Subject{i}) & ...
              strcmp(boltzmann_fits.Muscle, groups.Muscle{i}) & ...
              strcmp(boltzmann_fits.Block, groups.Block{i});
        pws_i = boltzmann_fits.PulseWidth(idx);
        rmt_i = RMT_all(idx);
        mt_current = zeros(1, num_pws);
        for j = 1:numel(pws_i)
            pw_idx = find(string(pws_i(j)) == target_pws);
            if ~isempty(pw_idx), mt_current(pw_idx) = rmt_i(j); end
        end

        row = row + 1;
        Subject(row) = groups.Subject{i}; Muscle(row) = groups.Muscle{i}; Block(row) = groups.Block{i};
        Criterion{row} = criterion_labels{c}; CriterionUV(row) = criteria_uv(c);

        if any(mt_current == 0 | isnan(mt_current)), continue; end
        try
            [SDTC(row), Rheobase(row), resnorm(row)] = utils.estTimeConstant(mt_current, fs, wvfrms, sdtc_opts);
            FitSuccess(row) = true;
        catch ME
            fprintf('    fit failed: %s %s %s (%d uV): %s\n', Subject(row), Muscle(row), Block(row), criteria_uv(c), ME.message);
        end
    end
end
SDTC_criterion = table(Subject, Muscle, Block, Criterion, CriterionUV, SDTC, Rheobase, resnorm, FitSuccess);

%% Self-check: 200 uV must reproduce SDTC_table
load(fullfile(cfg.dirs.results.tms.data, 'SDTC_table.mat'), 'SDTC_table');
C200 = SDTC_criterion(strcmp(SDTC_criterion.Criterion, 'C200'), :);
key_new   = strcat(C200.Subject, "|", C200.Muscle, "|", C200.Block);
key_canon = strcat(string(SDTC_table.Subject), "|", string(SDTC_table.Muscle), "|", string(SDTC_table.Block));
[tf, loc] = ismember(key_new, key_canon);
if height(C200) ~= height(SDTC_table) || ~all(tf)
    error('Self-check failed: 200 uV groups do not match SDTC_table.');
end
max_diff = max(abs([C200.SDTC - SDTC_table.SDTC(loc); C200.Rheobase - SDTC_table.Rheobase(loc)]), [], 'omitnan');
if max_diff > 1e-6
    error('Self-check failed: 200 uV refit differs from SDTC_table by %.3g', max_diff);
end
fprintf('Self-check passed: 200 uV reproduces SDTC_table (max diff %.2g)\n', max_diff);

%% Per criterion: exclude, BASELINE, normalise, collapse POST
collapsed_all = table();
for c = 1:n_crit
    Tc = SDTC_criterion(SDTC_criterion.CriterionUV == criteria_uv(c), :);
    Tc = Tc(~ismember(Tc.Subject, cfg.excluded_subjects), :);
    Tc = utils.computeBaselineAverage(Tc, {'PRE1', 'PRE2'}, 'BASELINE', true);
    if iscategorical(Tc.Block), Tc.Block = string(Tc.Block); end
    Tc = Tc(~ismember(Tc.Block, {'PRE1', 'PRE2'}), :);
    Tc = utils.NormalizeToGroupBaseline(Tc, {'SDTC', 'Rheobase'}, {'BASELINE'});   % this criterion's own baseline
    collapsed_all = [collapsed_all; utils.collapsePostBlocks(Tc, cfg.muscles, 'BASELINE')]; %#ok<AGROW>
end

%% Change scores; keep participants complete at every criterion x muscle
BL = collapsed_all(strcmp(collapsed_all.Block, 'BASELINE'), :);
PO = collapsed_all(strcmp(collapsed_all.Block, 'POST'), :);
[tf, loc] = ismember(strcat(string(BL.Subject), "|", string(BL.Muscle), "|", string(BL.Criterion)), ...
                     strcat(string(PO.Subject), "|", string(PO.Muscle), "|", string(PO.Criterion)));
if ~all(tf), error('Some BASELINE rows have no matching POST row.'); end
PO = PO(loc, :);

SDTC_change = table(BL.Subject, BL.Muscle, BL.Criterion, BL.CriterionUV, ...
    PO.norm_SDTC - BL.norm_SDTC, PO.norm_Rheobase - BL.norm_Rheobase, ...
    'VariableNames', {'Subject', 'Muscle', 'Criterion', 'CriterionUV', 'dSDTC_norm', 'dRheo_norm'});

subj_list = unique(SDTC_change.Subject);
complete = false(numel(subj_list), 1);
for si = 1:numel(subj_list)
    sub = SDTC_change(strcmp(SDTC_change.Subject, subj_list(si)), :);
    complete(si) = height(sub) == numel(cfg.muscles) * n_crit && ...
        all(~isnan(sub.dSDTC_norm)) && all(~isnan(sub.dRheo_norm));
end
SDTC_change = SDTC_change(ismember(SDTC_change.Subject, subj_list(complete)), :);
fprintf('Complete data at all criteria: N = %d (dropped: %s)\n', sum(complete), strjoin(cellstr(subj_list(~complete)), ', '));

%% Criterion x Muscle RM-ANOVAs on the change
fprintf('\n--- Criterion x Muscle RM-ANOVA: SDTC change ---\n');
criterionStats.ANOVA.dSDTC_norm = stats.twRMAnova(SDTC_change, cfg, {'Criterion', 'Muscle'}, 'dSDTC_norm', 'suppressPostHoc', false);
fprintf('\n--- Criterion x Muscle RM-ANOVA: rheobase change ---\n');
criterionStats.ANOVA.dRheo_norm = stats.twRMAnova(SDTC_change, cfg, {'Criterion', 'Muscle'}, 'dRheo_norm', 'suppressPostHoc', false);

%% Descriptives per criterion x muscle (plotted in Fig. S1)
measure_cols = {'dSDTC_norm', 'dRheo_norm'};
measure_names = {'SDTC_norm', 'Rheo_norm'};
d_rows = {};
for c = 1:n_crit
    for mi = 1:numel(cfg.muscles)
        idx = strcmp(SDTC_change.Criterion, criterion_labels{c}) & strcmp(SDTC_change.Muscle, cfg.muscles{mi});
        for k = 1:numel(measure_cols)
            v = SDTC_change.(measure_cols{k})(idx);
            v = v(~isnan(v));
            n = numel(v); se = std(v) / sqrt(n); tcrit = tinv(0.975, n - 1);
            d_rows(end+1, :) = {criterion_labels{c}, criteria_uv(c), cfg.muscles{mi}, measure_names{k}, ...
                n, mean(v), std(v), se, mean(v) - tcrit*se, mean(v) + tcrit*se, mean(v)/std(v)}; %#ok<SAGROW>
        end
    end
end
criterionStats.ChangeDescriptives = cell2table(d_rows, 'VariableNames', ...
    {'Criterion', 'CriterionUV', 'Muscle', 'Measure', 'N', 'Mean', 'SD', 'SE', 'CI_lo', 'CI_hi', 'dz'});
criterionStats.RetainedN = sum(complete);
criterionStats.SelfCheckMaxDiff = max_diff;

%% Save
save(fullfile(cfg.dirs.results.tms.stats, 'criterion_sensitivity.mat'), 'SDTC_criterion', 'SDTC_change', 'criterionStats');
fprintf('\nSaved criterion_sensitivity.mat\n');
fprintf('=== Criterion sensitivity complete ===\n');
