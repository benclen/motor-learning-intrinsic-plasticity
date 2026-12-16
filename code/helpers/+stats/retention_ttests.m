function [ttest_results, comp_data, comp_subjects] = retention_ttests(epoched_data, output_dir)
%RETENTION_TTESTS Retention comparisons (1hr, 24hr±FB) vs baseline
%   Fig. 2b. Each comparison uses its own complete-case sample.
%   Three paired t-tests with Holm correction.
%
%   Inputs:
%       epoched_data - table with epoched data for all subjects
%       output_dir - directory to save statistical results
%   Outputs:
%       ttest_results - table with paired t-test results
%       comp_data - {3 x 1} cell, each [n_subj x 2] (baseline, retention); used by
%                   the Fig. 2b panel
%       comp_subjects - {3 x 1} cell of the subject IDs in each comparison

if ~exist(output_dir, 'dir'), mkdir(output_dir); end

fprintf('\nRetention Analysis\n');
fprintf('==================\n');

all_subjects = unique(epoched_data.SubjectID);

% Define the 3 comparisons: each is baseline vs a retention block
comparisons = {
    'retention1',      'R1';
    'retention24_nf',  'R24-NF';
    'retention24_f',   'R24+FB';
};
n_comparisons = size(comparisons, 1);

% Extract paired data per comparison (each with its own sample)
comp_data = cell(n_comparisons, 1);  % each cell: [n_subj x 2] (baseline, retention)
comp_subjects = cell(n_comparisons, 1);

for c = 1:n_comparisons
    ret_block = comparisons{c, 1};
    baseline_vals = [];
    retention_vals = [];
    subj_ids = {};

    for s = 1:length(all_subjects)
        sid = all_subjects{s};

        b_data = epoched_data(strcmp(epoched_data.SubjectID, sid) & ...
                              strcmp(epoched_data.BlockType, 'baseline'), :);
        r_data = epoched_data(strcmp(epoched_data.SubjectID, sid) & ...
                              strcmp(epoched_data.BlockType, ret_block), :);

        if ~isempty(b_data) && ~isempty(r_data)
            baseline_vals(end+1) = mean(b_data.Mean_PeakAccel_ms2);
            retention_vals(end+1) = mean(r_data.Mean_PeakAccel_ms2);
            subj_ids{end+1} = sid;
        end
    end

    comp_data{c} = [baseline_vals(:), retention_vals(:)];
    comp_subjects{c} = subj_ids;
    fprintf('%s: n = %d subjects\n', comparisons{c,2}, length(subj_ids));
end

%% Paired t-tests with Holm correction
fprintf('\nPaired t-tests (Holm-corrected):\n');

results = [];
p_uncorr = nan(n_comparisons, 1);

for c = 1:n_comparisons
    d = comp_data{c};
    [~, p, ci, stats] = ttest(d(:,1), d(:,2));
    diff_scores = d(:,1) - d(:,2);
    cohens_d = mean(diff_scores) / std(diff_scores);

    r = struct();
    r.comparison = sprintf('B vs %s', comparisons{c,2});
    r.n = size(d, 1);
    r.mean_baseline = mean(d(:,1));
    r.sem_baseline = std(d(:,1)) / sqrt(r.n);
    r.mean_retention = mean(d(:,2));
    r.sem_retention = std(d(:,2)) / sqrt(r.n);
    r.mean_diff = mean(diff_scores);
    r.t_stat = stats.tstat;
    r.df = stats.df;
    r.p_uncorrected = p;
    r.cohens_d = cohens_d;
    r.ci_lower = ci(1);
    r.ci_upper = ci(2);

    p_uncorr(c) = p;
    results = [results; r];
end

% Holm correction
[p_sorted, sort_idx] = sort(p_uncorr);
p_holm = nan(n_comparisons, 1);
for i = 1:n_comparisons
    p_holm(sort_idx(i)) = min(1, p_sorted(i) * (n_comparisons - i + 1));
end
% Enforce monotonicity
for i = 2:n_comparisons
    p_holm(sort_idx(i)) = max(p_holm(sort_idx(i)), p_holm(sort_idx(i-1)));
end

for c = 1:n_comparisons
    results(c).p_holm = p_holm(c);
    results(c).sig_holm = p_holm(c) < 0.05;
end

ttest_results = struct2table(results);

% Display
for c = 1:n_comparisons
    r = results(c);
    fprintf('  %s: t(%d) = %.2f, p = %.4f, p_holm = %.4f, d = %.2f (n=%d)\n', ...
        r.comparison, r.df, r.t_stat, r.p_uncorrected, r.p_holm, r.cohens_d, r.n);
end

% Save results
writetable(ttest_results, fullfile(output_dir, 'retention_ttest_results.csv'));

end
