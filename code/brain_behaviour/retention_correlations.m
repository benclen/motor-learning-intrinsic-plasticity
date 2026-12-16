%% retention_correlations.m - Neurophysiology vs retention (1 h and 24 h)
% Paper: Results "Associations with short-term retention", Ext. Data Fig. 4,
%        Supplementary Tables S6B, S7B, S9.
%
% Spearman correlations between pre-to-post change in SDTC, rheobase and MEP amplitude
% (pulse-width-averaged) and retention (change in peak acceleration from baseline).
%
% 1-h retention, N = 34:
%   SECTION 1   Zero-order vs R1 (k = 3 per muscle)            Ext. Data Fig. 4, Table S6B
%   SECTION 2   Partial vs R1 (k = 4 per muscle): SDTC / rheobase controlling for MEP,
%               and MEP controlling for SDTC / rheobase. Described in the Methods; the
%               values are not reported (Table S6 gives partials for learning rate only).
%   SECTION 3   Each MEP pulse width vs R1 (APB only, no FDR)  Table S7B
% 24-h retention, N = 17 (Table S9; P values reported uncorrected):
%   SECTION 4   Zero-order vs R24 with feedback (k = 3 per muscle)
%   SECTION 5   Zero-order vs R24 without feedback (k = 3 per muscle)
% FDR = Benjamini-Hochberg within each muscle. CIs: 10,000 bootstrap resamples.
%
% Input:   results/brain_behaviour/data/correlation_data.mat (build_dataset)
% Output:  results/brain_behaviour/stats/retention_correlations.mat
%            primary_results  (R1 zero-order)      partial_results (R1 partial)
%            pw_sens_results  (R1 per pulse width) r24f_results, r24nf_results (24 h)
%          retention_correlations.csv, retention_partial_correlations.csv
%
% The correlation statistics come from the shared helpers stats.spearmanStats and
% stats.partialSpearmanStats.

if ~exist('cfg', 'var'), config; end

fprintf('\n=== Running Retention Correlation Analyses ===\n');

%% Load correlation data
temp = load(fullfile(cfg.dirs.results.brain_behaviour.data, 'correlation_data.mat'));
correlation_data = temp.correlation_data;
fprintf('Loaded correlation_data: %d rows\n', height(correlation_data));

muscles = cfg.muscles;

%% ========================================================================
%  SECTION 1: PRIMARY — Zero-Order Correlations vs R1 (k=3 per muscle)
%  ========================================================================
fprintf('\n\n%s\n', repmat('=', 1, 70));
fprintf('  SECTION 1: PRIMARY — Neurophys vs R1 Retention\n');
fprintf('%s\n', repmat('=', 1, 70));

% {neuro variable, behaviour variable, result name}
primary_pairs = {
    'abs_SDTC',        'abs_R1', 'abs_sdtc_vs_r1';
    'abs_Rheobase',    'abs_R1', 'abs_rheobase_vs_r1';
    'abs_MEP_pooled',  'abs_R1', 'abs_mep_pooled_vs_r1';
};
primary_results = runCorrelationSection(correlation_data, muscles, primary_pairs);

%% ========================================================================
%  SECTION 2: PRIMARY — Partial Correlations vs R1 (k=4 per muscle)
%  ========================================================================
fprintf('\n\n%s\n', repmat('=', 1, 70));
fprintf('  SECTION 2: PRIMARY — Partial Correlations (Independence Tests)\n');
fprintf('%s\n', repmat('=', 1, 70));

% Forward: {SDTC, Rheobase} vs R1, controlling MEP (PW-pooled)
% Reverse: MEP (PW-pooled) vs R1, controlling {SDTC, Rheobase}
% {neuro variable, behaviour variable, covariate, result name}
partial_pairs = {
    'abs_SDTC',       'abs_R1', 'abs_MEP_pooled', 'sdtc_vs_r1_ctrl_mep_pooled';
    'abs_Rheobase',   'abs_R1', 'abs_MEP_pooled', 'rheobase_vs_r1_ctrl_mep_pooled';
    'abs_MEP_pooled', 'abs_R1', 'abs_SDTC',       'mep_pooled_vs_r1_ctrl_sdtc';
    'abs_MEP_pooled', 'abs_R1', 'abs_Rheobase',   'mep_pooled_vs_r1_ctrl_rheobase';
};
n_partial = size(partial_pairs, 1);

partial_results = struct();
for p = 1:n_partial
    for m = 1:length(muscles)
        res = stats.partialSpearmanStats(correlation_data, muscles{m}, ...
            partial_pairs{p,1}, partial_pairs{p,2}, partial_pairs{p,3});
        partial_results.(sprintf('%s_%s', muscles{m}, partial_pairs{p,4})) = res;
    end
end

% FDR per muscle (k=4)
for m = 1:length(muscles)
    fields = cellfun(@(nm) sprintf('%s_%s', muscles{m}, nm), partial_pairs(:,4)', 'UniformOutput', false);
    pvals = cellfun(@(f) partial_results.(f).partial_p, fields);
    p_fdr = stats.bhFDR(pvals);
    for p = 1:n_partial
        partial_results.(fields{p}).partial_p_fdr = p_fdr(p);
    end
end

% Console output
for p = 1:n_partial
    fprintf('\n--- %s vs %s | ctrl %s ---\n', partial_pairs{p,1}, partial_pairs{p,2}, partial_pairs{p,3});
    for m = 1:length(muscles)
        printPartialStats(muscles{m}, partial_results.(sprintf('%s_%s', muscles{m}, partial_pairs{p,4})));
    end
end

%% ========================================================================
%  SECTION 3: SENSITIVITY — Zero-order MEP per pulse width vs R1 (APB only)
%  ========================================================================
fprintf('\n\n%s\n', repmat('=', 1, 70));
fprintf('  SECTION 3: SENSITIVITY — Zero-Order MEP PW Sensitivity (APB only)\n');
fprintf('%s\n', repmat('=', 1, 70));

pw_sensitivity_list = cfg.bb.mep_pulse_widths;
pw_sens_results = struct();

for pw_i = 1:length(pw_sensitivity_list)
    pw = pw_sensitivity_list(pw_i);
    mep_var = sprintf('abs_MEP_PW%d', pw);

    mdata = correlation_data(strcmp(correlation_data.Muscle, 'APB'), :);
    x = mdata.(mep_var);
    y = mdata.abs_R1;
    valid = ~isnan(x) & ~isnan(y);
    x = x(valid); y = y(valid);
    subj_labels = mdata.Subject(valid);

    res = stats.spearmanStats(x, y, subj_labels);
    res.neuro_var = mep_var;
    res.behav_var = 'abs_R1';
    res.muscle = 'APB';
    pw_sens_results.(sprintf('APB_abs_mep_pw%d_vs_r1', pw)) = res;

    printCorrelationStats(sprintf('APB %s', mep_var), res);
end

%% ========================================================================
%  SECTION 4: 24-h retention WITH feedback (k=3 per muscle)
%  ========================================================================
fprintf('\n\n%s\n', repmat('=', 1, 70));
fprintf('  SECTION 4: Neurophys vs R24+FB\n');
fprintf('%s\n', repmat('=', 1, 70));

r24f_pairs = {
    'abs_SDTC',        'abs_R24F', 'abs_sdtc_vs_r24f';
    'abs_Rheobase',    'abs_R24F', 'abs_rheobase_vs_r24f';
    'abs_MEP_pooled',  'abs_R24F', 'abs_mep_pooled_vs_r24f';
};
r24f_results = runCorrelationSection(correlation_data, muscles, r24f_pairs);

%% ========================================================================
%  SECTION 5: 24-h retention WITHOUT feedback (k=3 per muscle)
%  ========================================================================
fprintf('\n\n%s\n', repmat('=', 1, 70));
fprintf('  SECTION 5: Neurophys vs R24-FB\n');
fprintf('%s\n', repmat('=', 1, 70));

r24nf_pairs = {
    'abs_SDTC',        'abs_R24NF', 'abs_sdtc_vs_r24nf';
    'abs_Rheobase',    'abs_R24NF', 'abs_rheobase_vs_r24nf';
    'abs_MEP_pooled',  'abs_R24NF', 'abs_mep_pooled_vs_r24nf';
};
r24nf_results = runCorrelationSection(correlation_data, muscles, r24nf_pairs);

%% ========================================================================
%  SAVE ALL RESULTS
%  ========================================================================
fprintf('\n\n%s\n', repmat('=', 1, 70));
fprintf('  SAVING RESULTS\n');
fprintf('%s\n', repmat('=', 1, 70));

output_file = fullfile(cfg.dirs.results.brain_behaviour.stats, 'retention_correlations.mat');
save(output_file, 'primary_results', 'partial_results', 'pw_sens_results', ...
    'r24f_results', 'r24nf_results');
fprintf('Results saved to: %s\n', output_file);

% CSV: zero-order summary (Tables S6B, S7B, S9)
csv_rows = {};
zero_sections = {
    primary_pairs, primary_results, 'Primary_R1';
    r24f_pairs,    r24f_results,    'R24F';
    r24nf_pairs,   r24nf_results,   'R24NF';
};
for sec = 1:size(zero_sections, 1)
    pairs = zero_sections{sec, 1};
    results_struct = zero_sections{sec, 2};
    for p = 1:size(pairs, 1)
        for m = 1:length(muscles)
            res = results_struct.(sprintf('%s_%s', muscles{m}, pairs{p,3}));
            csv_rows{end+1} = buildCsvRow(zero_sections{sec, 3}, muscles{m}, ...
                pairs{p,1}, pairs{p,2}, res); %#ok<SAGROW>
        end
    end
end
pw_sens_fields = fieldnames(pw_sens_results);
for f = 1:length(pw_sens_fields)
    res = pw_sens_results.(pw_sens_fields{f});
    csv_rows{end+1} = buildCsvRow('PW_Zero_Order_Sensitivity', 'APB', ...
        res.neuro_var, res.behav_var, res); %#ok<SAGROW>
end

summary_table = cell2table(vertcat(csv_rows{:}), ...
    'VariableNames', {'Section', 'Muscle', 'NeuroVar', 'BehavVar', 'N', ...
    'Spearman_rho', 'CI_lo', 'CI_hi', 'p_uncorr', 'p_FDR', ...
    'LOO_min', 'LOO_max', 'LOO_range', 'Influential'});
writetable(summary_table, fullfile(cfg.dirs.results.brain_behaviour.stats, 'retention_correlations.csv'));

% CSV: R1 partial correlations
partial_csv_rows = {};
for p = 1:n_partial
    for m = 1:length(muscles)
        res = partial_results.(sprintf('%s_%s', muscles{m}, partial_pairs{p,4}));
        if ~isempty(res.influential_subjects)
            infl_str = strjoin(res.influential_subjects, ', ');
        else
            infl_str = '-';
        end
        partial_csv_rows{end+1} = {'Primary_Partial', muscles{m}, ...
            res.neuro_var, res.behav_var, res.covariate, res.n, ...
            res.partial_rho, res.partial_rho_ci(1), res.partial_rho_ci(2), ...
            res.partial_p, res.partial_p_fdr, ...
            res.zero_order_rho, res.zero_order_p, ...
            res.loo_min, res.loo_max, res.loo_range, {infl_str}}; %#ok<SAGROW>
    end
end

partial_table = cell2table(vertcat(partial_csv_rows{:}), ...
    'VariableNames', {'Section', 'Muscle', 'Predictor', 'BehavVar', 'Covariate', 'N', ...
    'Partial_rho', 'CI_lo', 'CI_hi', 'p_uncorr', 'p_FDR', ...
    'ZeroOrder_rho', 'ZeroOrder_p', ...
    'LOO_min', 'LOO_max', 'LOO_range', 'Influential'});
writetable(partial_table, fullfile(cfg.dirs.results.brain_behaviour.stats, 'retention_partial_correlations.csv'));
fprintf('CSV files saved to: %s\n', cfg.dirs.results.brain_behaviour.stats);

fprintf('\n=== Retention Correlation Analyses Complete ===\n');


%% ========== LOCAL FUNCTIONS ==========

function results = runCorrelationSection(correlation_data, muscles, pairs)
%RUNCORRELATIONSECTION Zero-order Spearman for each pair x muscle, then FDR per muscle
%   pairs: {neuro variable, behaviour variable, result name}; results fields are
%   <muscle>_<result name>. Pairs with missing values (24 h subsample) are dropped.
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

function row = buildCsvRow(section, muscle, neuro_var, behav_var, res)
    if ~isempty(res.influential_subjects)
        infl_str = strjoin(res.influential_subjects, ', ');
    else
        infl_str = '-';
    end
    row = {section, muscle, neuro_var, behav_var, res.n, ...
        res.spearman_rho, res.rho_ci(1), res.rho_ci(2), ...
        res.spearman_p, res.spearman_p_fdr, ...
        res.loo_min, res.loo_max, res.loo_range, {infl_str}};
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
