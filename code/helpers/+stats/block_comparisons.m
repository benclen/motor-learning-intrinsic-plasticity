function [anova_results, pairwise_results] = block_comparisons(epoched_data, output_dir)
%BLOCK_COMPARISONS Epoch-wise RM-ANOVA and post-hoc comparisons against baseline
%   Fig. 2a: one-way repeated-measures ANOVA across the baseline epoch and the 15
%   practice epochs (retention blocks excluded), then paired t-tests of every
%   practice epoch against baseline with Holm-Bonferroni correction.
%   Inputs:
%       epoched_data - table with epoched data for all subjects
%       output_dir - directory to save statistical results (CSV files)
%   Outputs:
%       anova_results - structure with ANOVA results
%       pairwise_results - table with pairwise comparison results

fprintf('Performing block comparison analysis...\n');

% Create epoch means for each subject
subjects = unique(epoched_data.SubjectID);

% Get all unique epoch labels (excluding 24h retention blocks)
all_epochs = unique(epoched_data.EpochLabel);
% Filter out 24h retention epochs (R24-B, R24-A, R24-D)
epoch_labels = all_epochs(~contains(all_epochs, 'R'));

% Initialize data matrix for ANOVA (subjects x epochs)
n_subjects = length(subjects);
n_epochs = length(epoch_labels);
epoch_means = nan(n_subjects, n_epochs);
subject_ids = cell(n_subjects, 1);

% Calculate epoch means for each subject
for s = 1:n_subjects
    subject_id = subjects{s};
    subject_ids{s} = subject_id;

    for e = 1:n_epochs
        epoch_data = epoched_data(strcmp(epoched_data.SubjectID, subject_id) & ...
                                  strcmp(epoched_data.EpochLabel, epoch_labels{e}), :);

        if ~isempty(epoch_data)
            epoch_means(s, e) = epoch_data.Mean_PeakAccel_ms2;
        end
    end
end

% Display epoch means
fprintf('\nEpoch means (m/s²):\n');
fprintf('Subject\t');
for e = 1:min(5, n_epochs)  % Display first 5 epochs for brevity
    fprintf('%s\t', epoch_labels{e});
end
fprintf('...\t');
for e = max(1, n_epochs-2):n_epochs  % Display last 3 epochs
    fprintf('%s\t', epoch_labels{e});
end
fprintf('\n');
for s = 1:n_subjects
    fprintf('%s\t', subject_ids{s});
    for e = 1:min(5, n_epochs)
        fprintf('%.2f\t', epoch_means(s, e));
    end
    fprintf('...\t');
    for e = max(1, n_epochs-2):n_epochs
        fprintf('%.2f\t', epoch_means(s, e));
    end
    fprintf('\n');
end

% Perform repeated measures ANOVA
fprintf('\nPerforming repeated measures ANOVA across all epochs...\n');

% Check for missing data
if any(isnan(epoch_means(:)))
    fprintf('Warning: Missing data detected. Using available data for ANOVA.\n');
    % Remove subjects with any missing data for ANOVA
    complete_subjects = all(~isnan(epoch_means), 2);
    anova_data = epoch_means(complete_subjects, :);
    n_complete = sum(complete_subjects);
    fprintf('Using %d subjects with complete data for ANOVA.\n', n_complete);
else
    anova_data = epoch_means;
    n_complete = n_subjects;
end

% Perform repeated measures ANOVA using fitrm
% Create valid variable names (replace hyphens with underscores)
valid_varnames = strrep(epoch_labels, '-', '_');
epoch_table = array2table(anova_data, 'VariableNames', valid_varnames);

% Build model formula
model_formula = [strjoin(valid_varnames, ','), '~1'];
rm = fitrm(epoch_table, model_formula, 'WithinDesign', ...
          table((1:n_epochs)', 'VariableNames', {'Epoch'}));

% Run the repeated measures ANOVA
anova_tbl = ranova(rm);

% Extract ANOVA results
anova_results = struct();
anova_results.table = anova_tbl;
anova_results.F = anova_tbl.F(1);
anova_results.p = anova_tbl.pValue(1);
anova_results.df_num = anova_tbl.DF(1);
anova_results.df_den = anova_tbl.DF(2);
anova_results.eta_squared = anova_tbl.SumSq(1) / (anova_tbl.SumSq(1) + anova_tbl.SumSq(2));

fprintf('ANOVA Results:\n');
fprintf('F(%d,%d) = %.3f, p = %.4f, η² = %.3f\n', ...
        anova_results.df_num, anova_results.df_den, ...
        anova_results.F, anova_results.p, anova_results.eta_squared);

% Perform post-hoc pairwise comparisons
fprintf('\nPerforming post-hoc pairwise comparisons (all epochs vs baseline)...\n');

% Find baseline index
baseline_idx = find(strcmp(epoch_labels, 'B'));
if isempty(baseline_idx)
    error('Baseline epoch not found in data');
end

% Define comparisons: all non-baseline epochs vs baseline
comparisons = {};
for e = 1:n_epochs
    if e ~= baseline_idx
        comparisons{end+1, 1} = [baseline_idx, e];
        comparisons{end, 2} = sprintf('B vs %s', epoch_labels{e});
    end
end

n_comparisons = size(comparisons, 1);
pairwise_data = [];

fprintf('Comparing baseline against %d practice/retention epochs...\n', n_comparisons);

for c = 1:n_comparisons
    idx1 = comparisons{c, 1}(1);
    idx2 = comparisons{c, 1}(2);
    comp_name = comparisons{c, 2};

    % Get data for this comparison
    data1 = epoch_means(:, idx1);  % Baseline
    data2 = epoch_means(:, idx2);  % Test epoch

    % Remove any NaN pairs
    valid_idx = ~isnan(data1) & ~isnan(data2);
    data1 = data1(valid_idx);
    data2 = data2(valid_idx);

    % Perform paired t-test
    [h, p, ci, stats] = ttest(data1, data2);

    % Calculate effect size (Cohen's d for paired samples)
    diff_scores = data1 - data2;
    cohens_d = mean(diff_scores) / std(diff_scores);

    % Calculate means and SEM
    mean1 = mean(data1);
    mean2 = mean(data2);
    sem1 = std(data1) / sqrt(length(data1));
    sem2 = std(data2) / sqrt(length(data2));
    mean_diff = mean1 - mean2;

    % Store results
    result = struct();
    result.comparison = comp_name;
    result.epoch1 = epoch_labels{idx1};
    result.epoch2 = epoch_labels{idx2};
    result.mean1 = mean1;
    result.sem1 = sem1;
    result.mean2 = mean2;
    result.sem2 = sem2;
    result.mean_diff = mean_diff;
    result.t_stat = stats.tstat;
    result.df = stats.df;
    result.p_uncorrected = p;
    result.cohens_d = cohens_d;
    result.ci_lower = ci(1);
    result.ci_upper = ci(2);
    result.n = length(data1);

    pairwise_data = [pairwise_data; result];
end

% Apply multiple comparison corrections
p_values = [pairwise_data.p_uncorrected];

% Holm-Bonferroni correction
[~, sort_idx] = sort(p_values);
p_holm = nan(size(p_values));
for i = 1:length(p_values)
    original_idx = sort_idx(i);
    p_holm(original_idx) = min(1, p_values(original_idx) * (n_comparisons - i + 1));
    if i > 1
        p_holm(original_idx) = max(p_holm(original_idx), p_holm(sort_idx(i-1)));
    end
end

% Add corrections to results
for c = 1:n_comparisons
    pairwise_data(c).p_holm = p_holm(c);
    pairwise_data(c).sig_uncorrected = p_values(c) < 0.05;
    pairwise_data(c).sig_holm = p_holm(c) < 0.05;
end

% Convert to table for easy viewing
pairwise_results = struct2table(pairwise_data);

% Display all results
fprintf('\nPairwise Comparison Results (baseline vs all epochs):\n');
fprintf('%-15s\t%-12s\t%-12s\t%-8s\t%-10s\t%-8s\t%-8s\n', ...
        'Comparison', 'Baseline', 'Epoch', 'Diff', 't', 'p_uncorr', 'p_holm');
fprintf('%-15s\t%-12s\t%-12s\t%-8s\t%-10s\t%-8s\t%-8s\n', ...
        '', '(SEM)', '(SEM)', '(CI)', '(df)', "Cohen's d", '');

for c = 1:height(pairwise_results)
    row = pairwise_results(c, :);
    fprintf('%-15s\t%.2f(%.2f)\t%.2f(%.2f)\t%.2f\t%.2f(%d)\t%.4f\t%.4f\n', ...
            row.comparison{1}, row.mean1, row.sem1, row.mean2, row.sem2, ...
            row.mean_diff, row.t_stat, row.df, row.p_uncorrected, ...
            row.p_holm);
    fprintf('%-15s\t%-12s\t%-12s\t[%.2f,%.2f]\t%-10s\td=%.2f\n', ...
            '', '', '', row.ci_lower, row.ci_upper, '', row.cohens_d);
end

% Display significant results summary
sig_results = pairwise_results(pairwise_results.sig_holm == 1, :);
fprintf('\nSummary: %d/%d comparisons significant after Holm correction (α=0.05)\n', ...
        height(sig_results), height(pairwise_results));

% Save results
fprintf('\nSaving statistical results...\n');

% Save ANOVA results
anova_file = fullfile(output_dir, 'epoch_anova_results.csv');
writetable(anova_tbl, anova_file);

% Save pairwise results
pairwise_file = fullfile(output_dir, 'epoch_pairwise_results.csv');
writetable(pairwise_results, pairwise_file);

fprintf('ANOVA results saved to: %s\n', anova_file);
fprintf('Pairwise results saved to: %s\n', pairwise_file);

end
