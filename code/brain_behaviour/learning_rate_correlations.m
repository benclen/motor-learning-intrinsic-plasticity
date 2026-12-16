%% learning_rate_correlations.m - Neurophysiology vs learning rate
% Paper: Results "Intrinsic excitability changes predict learning rate", Fig. 4,
%        Ext. Data Fig. 3a,b,d,e, Supplementary Tables S6A, S7A, S8.
%
% Spearman correlations between pre-to-post change in SDTC, rheobase and MEP amplitude
% (pulse-width-averaged) and the learning rate, in each muscle. N = 34.
%
%   SECTION 1   Zero-order vs mean within-block slope (k = 3 per muscle)  Fig. 4, Table S6A
%   SECTION 2   Partial vs mean slope (k = 4 per muscle)          Ext. Data Fig. 3, Table S6A
%               SDTC / rheobase controlling for MEP, and MEP controlling for SDTC / rheobase
%   SECTION 3a  Each MEP pulse width vs mean slope (APB only, no FDR)     Table S7A
%   SECTION 3b  SDTC / rheobase vs mean slope controlling for each MEP
%               pulse width (APB only, no FDR)                            Table S8
% FDR = Benjamini-Hochberg within each muscle. CIs: 10,000 bootstrap resamples.
%
% Input:   results/brain_behaviour/data/correlation_data.mat (build_dataset)
% Output:  results/brain_behaviour/stats/learning_rate_correlations.mat (all_stats, with the
%          sub-structs slope_mean_results, partial_mean_results, pw_zero_results,
%          pw_covar_results)
%          learning_rate_correlations.csv, learning_rate_partial_correlations.csv
%
% The correlation statistics come from the shared helpers stats.spearmanStats and
% stats.partialSpearmanStats.

if ~exist('cfg', 'var'), config; end

fprintf('\n=== Running Learning Rate Correlations ===\n');

%% Load correlation data (neurophysiology + behaviour + learning rates)
temp = load(fullfile(cfg.dirs.results.brain_behaviour.data, 'correlation_data.mat'));
correlation_data = temp.correlation_data;
fprintf('Loaded correlation_data: %d rows\n', height(correlation_data));

muscles = cfg.muscles;

%% ========================================================================
%  SECTION 1: PRIMARY — Neurophys vs Mean Within-Block Slope (k=3 per muscle)
%  ========================================================================
fprintf('\n\n%s\n', repmat('=', 1, 70));
fprintf('  SECTION 1: Neurophys vs Mean Within-Block Slope (PRIMARY)\n');
fprintf('%s\n', repmat('=', 1, 70));

% {neuro variable, behaviour variable, result name}
slope_mean_pairs = {
    'abs_SDTC',        'slope_mean', 'sdtc_vs_slope_mean';
    'abs_Rheobase',    'slope_mean', 'rheobase_vs_slope_mean';
    'abs_MEP_pooled',  'slope_mean', 'mep_pooled_vs_slope_mean';
};
slope_mean_results = runCorrelationSection(correlation_data, muscles, slope_mean_pairs);

%% ========================================================================
%  SECTION 2: PRIMARY — Partial correlations: Neurophys vs Mean Slope
%              controlling for MEP (PW-pooled) (forward + reverse, k=4 per muscle)
%  ========================================================================
fprintf('\n\n%s\n', repmat('=', 1, 70));
fprintf('  SECTION 2: Partial — Neurophys vs Mean Slope | ctrl MEP (PW-pooled)\n');
fprintf('%s\n', repmat('=', 1, 70));

% {neuro variable, behaviour variable, covariate, result name}
partial_mean_pairs = {
    'abs_SDTC',       'slope_mean', 'abs_MEP_pooled', 'sdtc_vs_slope_mean_ctrl_mep_pooled';
    'abs_Rheobase',   'slope_mean', 'abs_MEP_pooled', 'rheobase_vs_slope_mean_ctrl_mep_pooled';
    'abs_MEP_pooled', 'slope_mean', 'abs_SDTC',       'mep_pooled_vs_slope_mean_ctrl_sdtc';
    'abs_MEP_pooled', 'slope_mean', 'abs_Rheobase',   'mep_pooled_vs_slope_mean_ctrl_rheobase';
};
partial_mean_results = runPartialCorrelationSection(correlation_data, muscles, partial_mean_pairs);

%% ========================================================================
%  SECTION 3: SENSITIVITY (APB only, uncorrected)
%  ========================================================================
fprintf('\n\n%s\n', repmat('=', 1, 70));
fprintf('  SECTION 3: SENSITIVITY\n');
fprintf('%s\n', repmat('=', 1, 70));

% --- 3a: Zero-order MEP PW sensitivity (APB only, mean slope) — Table S7A ---
fprintf('\n--- 3a: Zero-Order MEP PW Sensitivity — Mean Slope (APB only) ---\n');

pw_zero_list = cfg.bb.mep_pulse_widths;
pw_zero_results = struct();

for pw_i = 1:length(pw_zero_list)
    pw = pw_zero_list(pw_i);
    mep_var = sprintf('abs_MEP_PW%d', pw);

    mdata = correlation_data(strcmp(correlation_data.Muscle, 'APB'), :);
    x = mdata.(mep_var);
    y = mdata.slope_mean;
    valid = ~isnan(x) & ~isnan(y);
    x = x(valid); y = y(valid);
    subj_labels = mdata.Subject(valid);

    res = stats.spearmanStats(x, y, subj_labels);
    field_name = sprintf('APB_mep_pw%d_vs_slope_mean', pw);
    res.neuro_var = mep_var;
    res.behav_var = 'slope_mean';
    res.muscle = 'APB';
    pw_zero_results.(field_name) = res;

    printCorrelationStats(sprintf('APB %s', mep_var), res);
end

% --- 3b: Partial MEP PW covariate sensitivity (APB only, mean slope) — Table S8 ---
fprintf('\n--- 3b: Partial MEP PW Covariate Sensitivity — Mean Slope (APB only) ---\n');

pw_covar_list = cfg.bb.mep_pulse_widths;
pw_covar_results = struct();

for pw_i = 1:length(pw_covar_list)
    pw = pw_covar_list(pw_i);
    covar_var = sprintf('abs_MEP_PW%d', pw);

    pw_pairs_3b = {
        'abs_SDTC',     'slope_mean', covar_var, sprintf('sdtc_vs_slope_mean_ctrl_mep%d', pw);
        'abs_Rheobase', 'slope_mean', covar_var, sprintf('rheobase_vs_slope_mean_ctrl_mep%d', pw);
    };

    fprintf('\n  --- Covariate: MEP PW%d (APB only) ---\n', pw);
    for p = 1:size(pw_pairs_3b, 1)
        res = stats.partialSpearmanStats(correlation_data, 'APB', ...
            pw_pairs_3b{p,1}, pw_pairs_3b{p,2}, pw_pairs_3b{p,3});
        pw_covar_results.(sprintf('APB_%s', pw_pairs_3b{p,4})) = res;
        printPartialStats(sprintf('APB %s', pw_pairs_3b{p,1}), res);
    end
end

%% ========================================================================
%  SAVE RESULTS
%  ========================================================================
fprintf('\n\n%s\n', repmat('=', 1, 70));
fprintf('  SAVING RESULTS\n');
fprintf('%s\n', repmat('=', 1, 70));

all_stats = struct(...
    'slope_mean_results', slope_mean_results, ...
    'partial_mean_results', partial_mean_results, ...
    'pw_zero_results', pw_zero_results, ...
    'pw_covar_results', pw_covar_results);

output_mat = fullfile(cfg.dirs.results.brain_behaviour.stats, 'learning_rate_correlations.mat');
save(output_mat, 'all_stats');
fprintf('Results saved: %s\n', output_mat);

% CSV summary — zero-order correlations (Tables S6A, S7A)
csv_rows = {};
row_idx = 0;
for p = 1:size(slope_mean_pairs, 1)
    for m = 1:length(muscles)
        muscle = muscles{m};
        res = slope_mean_results.(sprintf('%s_%s', muscle, slope_mean_pairs{p,3}));
        row_idx = row_idx + 1;
        csv_rows{row_idx} = {'slope_mean', muscle, slope_mean_pairs{p,1}, slope_mean_pairs{p,2}, ...
            res.n, res.spearman_rho, res.rho_ci(1), res.rho_ci(2), ...
            res.spearman_p, res.spearman_p_fdr, ...
            res.loo_min, res.loo_max, length(res.influential_subjects)}; %#ok<SAGROW>
    end
end

% PW zero-order sensitivity (APB only)
pw_zero_fields = fieldnames(pw_zero_results);
for f = 1:length(pw_zero_fields)
    res = pw_zero_results.(pw_zero_fields{f});
    row_idx = row_idx + 1;
    csv_rows{row_idx} = {'PW_Zero_Order_Sensitivity', 'APB', ...
        res.neuro_var, res.behav_var, ...
        res.n, res.spearman_rho, res.rho_ci(1), res.rho_ci(2), ...
        res.spearman_p, res.spearman_p_fdr, ...
        res.loo_min, res.loo_max, length(res.influential_subjects)}; %#ok<SAGROW>
end

csv_table = cell2table(vertcat(csv_rows{:}), ...
    'VariableNames', {'Section', 'Muscle', 'NeuroVar', 'BehavVar', ...
    'N', 'Spearman_rho', 'CI_lo', 'CI_hi', 'p', 'p_FDR', 'LOO_min', 'LOO_max', 'N_influential'});
writetable(csv_table, fullfile(cfg.dirs.results.brain_behaviour.stats, 'learning_rate_correlations.csv'));

% CSV summary — partial correlations (Tables S6A, S8)
partial_csv_rows = {};
row_idx = 0;
for p = 1:size(partial_mean_pairs, 1)
    for m = 1:length(muscles)
        muscle = muscles{m};
        res = partial_mean_results.(sprintf('%s_%s', muscle, partial_mean_pairs{p,4}));
        row_idx = row_idx + 1;
        partial_csv_rows{row_idx} = partialCsvRow('partial_mean', res); %#ok<SAGROW>
    end
end

% PW covariate sensitivity (APB only)
pw_covar_fields = fieldnames(pw_covar_results);
for f = 1:length(pw_covar_fields)
    row_idx = row_idx + 1;
    partial_csv_rows{row_idx} = partialCsvRow('PW_Covariate_Sensitivity', ...
        pw_covar_results.(pw_covar_fields{f})); %#ok<SAGROW>
end

partial_csv_table = cell2table(vertcat(partial_csv_rows{:}), ...
    'VariableNames', {'Section', 'Muscle', 'NeuroVar', 'BehavVar', 'Covariate', ...
    'N', 'Partial_rho', 'CI_lo', 'CI_hi', 'p', 'p_FDR', 'ZeroOrder_rho', 'ZeroOrder_p', ...
    'LOO_min', 'LOO_max', 'N_influential'});
writetable(partial_csv_table, fullfile(cfg.dirs.results.brain_behaviour.stats, 'learning_rate_partial_correlations.csv'));
fprintf('CSVs saved to: %s\n', cfg.dirs.results.brain_behaviour.stats);

fprintf('\n=== Learning Rate Correlations Complete ===\n');


%% ========== LOCAL FUNCTIONS ==========

function results = runCorrelationSection(correlation_data, muscles, pairs)
%RUNCORRELATIONSECTION Zero-order Spearman for each pair x muscle, then FDR per muscle
%   pairs: {neuro variable, behaviour variable, result name}; results fields are
%   <muscle>_<result name>.
    n_pairs = size(pairs, 1);
    results = struct();

    for p = 1:n_pairs
        for m = 1:length(muscles)
            muscle = muscles{m};
            mdata = correlation_data(strcmp(correlation_data.Muscle, muscle), :);
            x = mdata.(pairs{p,1});
            y = mdata.(pairs{p,2});
            valid = ~isnan(x) & ~isnan(y);
            x = x(valid); y = y(valid);
            subj_labels = mdata.Subject(valid);

            res = stats.spearmanStats(x, y, subj_labels);
            res.neuro_var = pairs{p,1};
            res.behav_var = pairs{p,2};
            res.muscle = muscle;
            results.(sprintf('%s_%s', muscle, pairs{p,3})) = res;
        end
    end

    % FDR correction per muscle (k = n_pairs)
    for m = 1:length(muscles)
        fields = cellfun(@(nm) sprintf('%s_%s', muscles{m}, nm), pairs(:,3)', 'UniformOutput', false);
        pvals = cellfun(@(f) results.(f).spearman_p, fields);
        p_fdr = stats.bhFDR(pvals);
        for p = 1:n_pairs
            results.(fields{p}).spearman_p_fdr = p_fdr(p);
        end
    end

    % Console output
    for p = 1:n_pairs
        fprintf('\n--- %s vs %s ---\n', pairs{p,1}, pairs{p,2});
        for m = 1:length(muscles)
            printCorrelationStats(muscles{m}, results.(sprintf('%s_%s', muscles{m}, pairs{p,3})));
        end
    end
end

function results = runPartialCorrelationSection(correlation_data, muscles, pairs)
%RUNPARTIALCORRELATIONSECTION Partial Spearman for each pair x muscle, then FDR per muscle
%   pairs: {neuro variable, behaviour variable, covariate, result name}
    n_pairs = size(pairs, 1);
    results = struct();

    for p = 1:n_pairs
        for m = 1:length(muscles)
            res = stats.partialSpearmanStats(correlation_data, muscles{m}, ...
                pairs{p,1}, pairs{p,2}, pairs{p,3});
            results.(sprintf('%s_%s', muscles{m}, pairs{p,4})) = res;
        end
    end

    % FDR correction per muscle (k = n_pairs)
    for m = 1:length(muscles)
        fields = cellfun(@(nm) sprintf('%s_%s', muscles{m}, nm), pairs(:,4)', 'UniformOutput', false);
        pvals = cellfun(@(f) results.(f).partial_p, fields);
        p_fdr = stats.bhFDR(pvals);
        for p = 1:n_pairs
            results.(fields{p}).partial_p_fdr = p_fdr(p);
        end
    end

    % Console output
    for p = 1:n_pairs
        fprintf('\n--- %s vs %s | ctrl %s ---\n', pairs{p,1}, pairs{p,2}, pairs{p,3});
        for m = 1:length(muscles)
            printPartialStats(muscles{m}, results.(sprintf('%s_%s', muscles{m}, pairs{p,4})));
        end
    end
end

function row = partialCsvRow(section, res)
    row = {section, res.muscle, res.neuro_var, res.behav_var, res.covariate, ...
        res.n, res.partial_rho, res.partial_rho_ci(1), res.partial_rho_ci(2), ...
        res.partial_p, res.partial_p_fdr, ...
        res.zero_order_rho, res.zero_order_p, ...
        res.loo_min, res.loo_max, length(res.influential_subjects)};
end

function printCorrelationStats(label, res)
    fprintf('  %s (N=%d):\n', label, res.n);
    fprintf('    Spearman:  rho=%.3f  95%%CI [%.3f, %.3f]  p=%s\n', ...
        res.spearman_rho, res.rho_ci(1), res.rho_ci(2), formatPval(res.spearman_p));
    if ~isnan(res.spearman_p_fdr)
        fprintf('               p_FDR=%s\n', formatPval(res.spearman_p_fdr));
    end
    fprintf('    LOO range: [%.2f, %.2f]\n', res.loo_min, res.loo_max);
end

function printPartialStats(label, res)
    fprintf('  %s (N=%d):\n', label, res.n);
    fprintf('    Partial Spearman:  rho=%.3f  95%%CI [%.3f, %.3f]  p=%s\n', ...
        res.partial_rho, res.partial_rho_ci(1), res.partial_rho_ci(2), formatPval(res.partial_p));
    if ~isnan(res.partial_p_fdr)
        fprintf('                       p_FDR=%s\n', formatPval(res.partial_p_fdr));
    end
    fprintf('    Zero-order:        rho=%.3f  p=%s\n', res.zero_order_rho, formatPval(res.zero_order_p));
    fprintf('    LOO range: [%.3f, %.3f]\n', res.loo_min, res.loo_max);
end

function s = formatPval(p)
    if p < 0.001
        s = '< .001';
    else
        s = sprintf('%.3f', p);
    end
end
