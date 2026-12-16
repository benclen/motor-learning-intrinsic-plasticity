function res = spearmanStats(x, y, subj_labels)
% spearmanStats - Spearman correlation with bootstrap CI and leave-one-out diagnostics
%
% Used by every brain-behaviour zero-order correlation (Fig. 4, Ext. Data Fig. 4,
% Tables S6, S7, S9).
%
% Inputs:
%   x, y         column vectors with no NaNs (remove missing pairs first)
%   subj_labels  cellstr of participant IDs, same order as x and y
%
% Output struct fields:
%   n, spearman_rho, spearman_p
%   spearman_p_fdr        NaN here; filled in by the caller (stats.bhFDR over a family)
%   rho_ci                95% bootstrap CI (10,000 resamples, rng(42) reset on every call,
%                         so the CI does not depend on the order of calls)
%   loo_rho, loo_min, loo_max, loo_range, loo_*_subject
%                         leave-one-out rho (the "LOO range" in the SI tables)
%   loo_delta, influential_subjects, influential_idx
%                         participants whose removal shifts rho by more than 0.10
%   sensitivity, sensitivity_all
%                         rho/p without each influential participant, and without all
%                         of them (diagnostic only; not reported in the paper)

    n = length(x);
    [r_s, p_s] = corr(x, y, 'Type', 'Spearman');

    % Bootstrap 95% CI for rho
    n_boot = 10000;
    old_rng = rng(42);
    boot_rho = NaN(n_boot, 1);
    for b = 1:n_boot
        idx = randsample(n, n, true);
        boot_rho(b) = corr(x(idx), y(idx), 'Type', 'Spearman');
    end
    rng(old_rng);
    rho_ci = [prctile(boot_rho, 2.5), prctile(boot_rho, 97.5)];

    % LOO sensitivity
    loo_rho = NaN(n, 1);
    for i = 1:n
        idx = true(n, 1);
        idx(i) = false;
        loo_rho(i) = corr(x(idx), y(idx), 'Type', 'Spearman');
    end
    [loo_min, loo_min_idx] = min(loo_rho);
    [loo_max, loo_max_idx] = max(loo_rho);
    loo_range = loo_max - loo_min;

    % LOO-delta influential detection
    loo_delta = abs(loo_rho - r_s);
    influential_idx = find(loo_delta > 0.10);

    % Sensitivity: drop each influential subject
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

    % Sensitivity: drop ALL influential at once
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

    res = struct(...
        'n', n, ...
        'spearman_rho', r_s, ...
        'spearman_p', p_s, ...
        'spearman_p_fdr', NaN, ...
        'rho_ci', rho_ci, ...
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
