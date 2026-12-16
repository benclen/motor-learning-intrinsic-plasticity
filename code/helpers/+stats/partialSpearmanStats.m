function res = partialSpearmanStats(data, muscle, neuro_var, behav_var, covar_var)
% partialSpearmanStats - Spearman partial correlation with bootstrap CI and LOO diagnostics
%
% Used by every brain-behaviour partial correlation (Ext. Data Fig. 3a,b,d,e,
% Tables S6A, S8).
%
% Inputs:
%   data       correlation_data (one row per participant x muscle)
%   muscle     'APB' or 'ADM'
%   neuro_var  predictor column, e.g. 'abs_SDTC'
%   behav_var  outcome column, e.g. 'slope_mean'
%   covar_var  covariate column partialled out of both, e.g. 'abs_MEP_pooled'
%   Rows with a NaN in any of the three columns are dropped.
%
% Output struct fields:
%   muscle, neuro_var, behav_var, covariate, n
%   partial_rho, partial_p
%   partial_p_fdr         NaN here; filled in by the caller (stats.bhFDR over a family)
%   partial_rho_ci        95% bootstrap CI (10,000 resamples, rng(42) reset on every call)
%   zero_order_rho, zero_order_p   the same pair without the covariate
%   loo_*, influential_*, sensitivity, sensitivity_all
%                         leave-one-out diagnostics, as in stats.spearmanStats

    mdata = data(strcmp(data.Muscle, muscle), :);

    x = mdata.(neuro_var);
    y = mdata.(behav_var);
    z = mdata.(covar_var);
    valid = ~isnan(x) & ~isnan(y) & ~isnan(z);
    x = x(valid); y = y(valid); z = z(valid);
    n = length(x);
    subj_labels = mdata.Subject(valid);

    [rho_partial, p_partial] = partialcorr(x, y, z, 'Type', 'Spearman');
    [rho_zero, p_zero] = corr(x, y, 'Type', 'Spearman');

    % Bootstrap 95% CI for partial rho
    n_boot = 10000;
    old_rng = rng(42);
    boot_rho_partial = NaN(n_boot, 1);
    for b = 1:n_boot
        idx_b = randsample(n, n, true);
        boot_rho_partial(b) = partialcorr(x(idx_b), y(idx_b), z(idx_b), 'Type', 'Spearman');
    end
    rng(old_rng);
    partial_rho_ci = [prctile(boot_rho_partial, 2.5), prctile(boot_rho_partial, 97.5)];

    % LOO sensitivity (partial correlation)
    loo_rho = NaN(n, 1);
    for i = 1:n
        idx = true(n, 1);
        idx(i) = false;
        loo_rho(i) = partialcorr(x(idx), y(idx), z(idx), 'Type', 'Spearman');
    end
    [loo_min, loo_min_idx] = min(loo_rho);
    [loo_max, loo_max_idx] = max(loo_rho);
    loo_range = loo_max - loo_min;

    loo_delta = abs(loo_rho - rho_partial);
    influential_idx = find(loo_delta > 0.10);

    sensitivity = struct('subject', {}, 'rho', {}, 'p', {}, 'n', {});
    for i = 1:length(influential_idx)
        idx_drop = true(n, 1);
        idx_drop(influential_idx(i)) = false;
        [rho_drop, p_drop] = partialcorr(x(idx_drop), y(idx_drop), z(idx_drop), 'Type', 'Spearman');
        sensitivity(i).subject = subj_labels{influential_idx(i)};
        sensitivity(i).rho = rho_drop;
        sensitivity(i).p = p_drop;
        sensitivity(i).n = sum(idx_drop);
    end

    sensitivity_all = struct('subjects', {{}}, 'rho', NaN, 'p', NaN, 'n', NaN);
    if ~isempty(influential_idx)
        idx_drop_all = true(n, 1);
        idx_drop_all(influential_idx) = false;
        [rho_all, p_all] = partialcorr(x(idx_drop_all), y(idx_drop_all), z(idx_drop_all), 'Type', 'Spearman');
        sensitivity_all.subjects = subj_labels(influential_idx);
        sensitivity_all.rho = rho_all;
        sensitivity_all.p = p_all;
        sensitivity_all.n = sum(idx_drop_all);
    end

    res = struct(...
        'muscle', muscle, ...
        'neuro_var', neuro_var, ...
        'behav_var', behav_var, ...
        'covariate', covar_var, ...
        'n', n, ...
        'partial_rho', rho_partial, ...
        'partial_p', p_partial, ...
        'partial_p_fdr', NaN, ...
        'partial_rho_ci', partial_rho_ci, ...
        'zero_order_rho', rho_zero, ...
        'zero_order_p', p_zero, ...
        'influential_subjects', {subj_labels(influential_idx)}, ...
        'influential_idx', influential_idx, ...
        'loo_rho', loo_rho, ...
        'loo_delta', loo_delta, ...
        'loo_min', loo_min, ...
        'loo_min_subject', subj_labels(loo_min_idx), ...
        'loo_max', loo_max, ...
        'loo_max_subject', subj_labels(loo_max_idx), ...
        'loo_range', loo_range, ...
        'sensitivity', sensitivity, ...
        'sensitivity_all', sensitivity_all);
end
