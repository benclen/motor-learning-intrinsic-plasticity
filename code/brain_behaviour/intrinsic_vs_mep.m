%% intrinsic_vs_mep.m - Intrinsic excitability change vs MEP amplitude change
% Paper: Results (dissociation of intrinsic and MEP changes), Ext. Data Fig. 3c,f.
%
% Spearman correlations, within each muscle, between pre-to-post change in SDTC or
% rheobase and change in MEP amplitude (pulse-width-averaged, collapsed POST).
% FDR = Benjamini-Hochberg across the two correlations within each muscle (k = 2).
% Same sample as the other brain-behaviour analyses (correlation_data, N = 34).
%
% Input:   results/brain_behaviour/data/correlation_data.mat (build_dataset)
% Output:  results/brain_behaviour/stats/intrinsic_vs_mep.mat
%            all_results           one struct per muscle x pair
%            apb_table, adm_table  summary tables (also as CSV)
%
% all_results.*.sensitivity also holds each correlation after dropping influential
% participants (not reported in the paper).

if ~exist('cfg', 'var'), config; end

fprintf('\n=== Running Intrinsic vs MEP Correlation Analyses ===\n');

%% Load correlation data
temp = load(fullfile(cfg.dirs.results.brain_behaviour.data, 'correlation_data.mat'));
correlation_data = temp.correlation_data;
fprintf('Loaded correlation_data: %d rows\n', height(correlation_data));

muscles = cfg.muscles;

% Storage for all results
all_results = struct();

%% ========================================================================
%  SECTION 1: SDTC/Rheobase vs MEP (PW-pooled) (k=2 per muscle)
%  ========================================================================
fprintf('\n\n%s\n', repmat('=', 1, 70));
fprintf('  Axonal excitability vs MEP (PW-pooled)\n');
fprintf('%s\n', repmat('=', 1, 70));

% {x variable, y variable, result name}
primary_pairs = {
    'abs_SDTC',     'abs_MEP_pooled', 'abs_sdtc_vs_mep_pooled';
    'abs_Rheobase', 'abs_MEP_pooled', 'abs_rheobase_vs_mep_pooled';
};

all_results = run_correlations(correlation_data, primary_pairs, muscles, all_results);
all_results = apply_fdr(all_results, primary_pairs, muscles, 'PRIMARY');

%% ========== SUMMARY TABLES ==========
n_all = size(primary_pairs, 1);

for m = 1:length(muscles)
    muscle = muscles{m};
    fprintf('\n\n========== %s NEUROPHYS CORRELATION SUMMARY (FDR-corrected) ==========\n', muscle);

    summary_rows = cell(n_all, 1);
    for i = 1:n_all
        field_name = sprintf('%s_%s', muscle, primary_pairs{i, 3});
        s = all_results.(field_name);
        n_infl = length(s.influential_subjects);
        if n_infl > 0
            infl_str = strjoin(s.influential_subjects, ', ');
        else
            infl_str = '-';
        end
        summary_rows{i} = {s.x_var, s.y_var, s.n, ...
            s.spearman_rho, s.spearman_p, s.spearman_p_fdr, ...
            s.loo_min, s.loo_max, s.loo_range, {infl_str}};
    end

    tbl = cell2table(vertcat(summary_rows{:}), ...
        'VariableNames', {'X_Var', 'Y_Var', 'N', ...
        'Spearman_rho', 'p_uncorr', 'p_FDR', ...
        'LOO_min', 'LOO_max', 'LOO_range', 'Influential'});

    disp(tbl);

    if strcmp(muscle, 'APB')
        apb_table = tbl;
    else
        adm_table = tbl;
    end
end

%% ========== SAVE ==========
output_file = fullfile(cfg.dirs.results.brain_behaviour.stats, 'intrinsic_vs_mep.mat');
save(output_file, 'all_results', 'apb_table', 'adm_table');
fprintf('\nIntrinsic vs MEP stats saved to: %s\n', output_file);

writetable(apb_table, fullfile(cfg.dirs.results.brain_behaviour.stats, 'intrinsic_vs_mep_apb.csv'));
writetable(adm_table, fullfile(cfg.dirs.results.brain_behaviour.stats, 'intrinsic_vs_mep_adm.csv'));
fprintf('CSV files saved to: %s\n', cfg.dirs.results.brain_behaviour.stats);


%% ========== LOCAL FUNCTIONS ==========

function all_results = run_correlations(correlation_data, corr_pairs, muscles, all_results)
%RUN_CORRELATIONS Compute Spearman, LOO-delta influence detection for each pair/muscle
%   No bootstrap CI here (none is reported for these correlations), so this keeps its
%   own code rather than using stats.spearmanStats.
    n_pairs = size(corr_pairs, 1);

    for p = 1:n_pairs
        x_var = corr_pairs{p, 1};
        y_var = corr_pairs{p, 2};
        res_name = corr_pairs{p, 3};

        fprintf('\n--- %s vs %s ---\n', x_var, y_var);

        for m = 1:length(muscles)
            muscle = muscles{m};
            mdata = correlation_data(strcmp(correlation_data.Muscle, muscle), :);

            x = mdata.(x_var);
            y = mdata.(y_var);

            % Remove NaN pairs
            valid = ~isnan(x) & ~isnan(y);
            x = x(valid);
            y = y(valid);
            n = length(x);
            subj_labels = mdata.Subject(valid);

            % --- Spearman correlation ---
            [r_s, p_s] = corr(x, y, 'Type', 'Spearman');

            % --- Leave-one-out sensitivity (Spearman) ---
            loo_rho = NaN(n, 1);
            for i = 1:n
                idx = true(n, 1);
                idx(i) = false;
                loo_rho(i) = corr(x(idx), y(idx), 'Type', 'Spearman');
            end
            [loo_min, loo_min_idx] = min(loo_rho);
            [loo_max, loo_max_idx] = max(loo_rho);
            loo_range = loo_max - loo_min;

            % --- LOO-delta influence detection ---
            loo_delta = abs(loo_rho - r_s);
            influential_idx = find(loo_delta > 0.10);

            % --- Sensitivity: Spearman dropping each influential subject ---
            sensitivity = struct('subject', {}, 'rho', {}, 'p', {}, 'n', {});
            for i = 1:length(influential_idx)
                idx_drop = true(n, 1);
                idx_drop(influential_idx(i)) = false;
                [rho_drop, p_drop] = corr(x(idx_drop), y(idx_drop), 'Type', 'Spearman');
                sensitivity(i).subject = subj_labels{influential_idx(i)};
                sensitivity(i).rho = rho_drop;
                sensitivity(i).p = p_drop;
                sensitivity(i).n = sum(idx_drop);
            end

            % --- Sensitivity: drop ALL influential subjects at once ---
            sensitivity_all = struct('subjects', {{}}, 'rho', NaN, 'p', NaN, 'n', NaN);
            if ~isempty(influential_idx)
                idx_drop_all = true(n, 1);
                idx_drop_all(influential_idx) = false;
                [rho_all, p_all] = corr(x(idx_drop_all), y(idx_drop_all), 'Type', 'Spearman');
                sensitivity_all.subjects = subj_labels(influential_idx);
                sensitivity_all.rho = rho_all;
                sensitivity_all.p = p_all;
                sensitivity_all.n = sum(idx_drop_all);
            end

            % --- Store results ---
            field_name = sprintf('%s_%s', muscle, res_name);
            all_results.(field_name) = struct(...
                'muscle', muscle, ...
                'x_var', x_var, ...
                'y_var', y_var, ...
                'n', n, ...
                'spearman_rho', r_s, ...
                'spearman_p', p_s, ...
                'spearman_p_fdr', NaN, ... % filled in later
                'influential_subjects', {subj_labels(influential_idx)}, ...
                'loo_rho', loo_rho, ...
                'loo_delta', loo_delta, ...
                'loo_min', loo_min, ...
                'loo_min_subject', subj_labels(loo_min_idx), ...
                'loo_max', loo_max, ...
                'loo_max_subject', subj_labels(loo_max_idx), ...
                'loo_range', loo_range, ...
                'sensitivity', sensitivity, ...
                'sensitivity_all', sensitivity_all);

            % --- Console output ---
            fprintf('  %s (N=%d):\n', muscle, n);
            fprintf('    Spearman:   rho=%.3f  p=%s\n', r_s, formatPval(p_s));
            fprintf('    LOO rho range: [%.3f, %.3f] (range=%.3f)\n', loo_min, loo_max, loo_range);
        end
    end
end

function all_results = apply_fdr(all_results, corr_pairs, muscles, label)
%APPLY_FDR Benjamini-Hochberg FDR correction, one family per muscle
    n_pairs = size(corr_pairs, 1);

    for m = 1:length(muscles)
        muscle = muscles{m};
        muscle_fields = cell(1, n_pairs);
        muscle_pvals = NaN(1, n_pairs);
        for p = 1:n_pairs
            muscle_fields{p} = sprintf('%s_%s', muscle, corr_pairs{p, 3});
            muscle_pvals(p) = all_results.(muscle_fields{p}).spearman_p;
        end

        fdr_vals = stats.bhFDR(muscle_pvals);

        fprintf('\n\n========== FDR CORRECTION [%s] — %s (k=%d) ==========\n', label, muscle, n_pairs);
        fprintf('  %-40s  p_raw     p_fdr\n', 'Correlation');
        fprintf('  %-40s  --------  --------\n', '');
        for i = 1:n_pairs
            all_results.(muscle_fields{i}).spearman_p_fdr = fdr_vals(i);
            fprintf('  %-40s  %-8s  %-8s\n', muscle_fields{i}, ...
                formatPval(muscle_pvals(i)), formatPval(fdr_vals(i)));
        end
    end
end

function s = formatPval(p)
%FORMATPVAL Format p-value for display
    if p < 0.001
        s = '< .001';
    else
        s = sprintf('%.3f', p);
    end
end
