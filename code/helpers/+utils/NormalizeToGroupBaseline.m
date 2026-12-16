function output_table = NormalizeToGroupBaseline(input_table, measure_vars, baseline_blocks, group_vars)
%% NORMALIZETOGROUPBASELINE Normalize measures to the grand mean baseline per group
%
% Divides all values by the grand mean baseline across all subjects within
% each group. Retains between-subject variance in baseline measurements by
% using a common reference point per group rather than individual baselines.
%
% INPUTS:
%   input_table     - Table with data (must have Subject, Muscle, Block columns)
%   measure_vars    - Cell array of raw measure column names (e.g., {'SDTC', 'Rheobase'})
%   baseline_blocks - Cell array of baseline block names (e.g., {'BASELINE'})
%   group_vars      - Cell array of columns defining normalization groups
%                     (default: {'Muscle'})
%                     Use {'Muscle','PulseWidth'} for data with multiple pulse widths
%                     to avoid pooling across pulse widths.
%
% OUTPUT:
%   output_table    - Input table with UPDATED norm_* columns
%
% Formula:
%   norm_* = raw_value / grand_mean_baseline_for_group
%
% Note: norm_* columns are overwritten. Subjects above the group mean will
% have norm_ > 1 at baseline; subjects below will have norm_ < 1.
% The GROUP MEAN at baseline is exactly 1.0.

if nargin < 4 || isempty(group_vars)
    group_vars = {'Muscle'};
end

% Copy input table to output table
output_table = input_table;

% Check required columns exist
required_cols = [{'Subject', 'Block'}, group_vars];
for i = 1:length(required_cols)
    if ~ismember(required_cols{i}, output_table.Properties.VariableNames)
        error('Input table must contain column: %s', required_cols{i});
    end
end

% Initialize norm_ columns if they don't exist
for i = 1:length(measure_vars)
    norm_col_name = ['norm_' measure_vars{i}];
    if ~ismember(norm_col_name, output_table.Properties.VariableNames)
        output_table.(norm_col_name) = NaN(height(output_table), 1);
    end
end

% Get unique group combinations
group_combos = unique(output_table(:, group_vars), 'rows', 'stable');

fprintf('Calculating group-mean baseline normalization...\n');

for g = 1:height(group_combos)
    % Build logical mask for this group
    group_mask = true(height(output_table), 1);
    group_label = '';
    for c = 1:length(group_vars)
        col = group_vars{c};
        val = group_combos.(col)(g);
        if iscell(val), val = val{1}; end
        if isnumeric(val) || islogical(val)
            group_mask = group_mask & (output_table.(col) == val);
            group_label = [group_label sprintf('%s=%g ', col, val)]; %#ok<AGROW>
        else
            group_mask = group_mask & strcmp(output_table.(col), val);
            group_label = [group_label sprintf('%s=%s ', col, val)]; %#ok<AGROW>
        end
    end
    group_label = strtrim(group_label);

    % Build baseline block mask
    if iscategorical(output_table.Block)
        block_mask = false(height(output_table), 1);
        for b = 1:length(baseline_blocks)
            block_mask = block_mask | (output_table.Block == baseline_blocks{b});
        end
    else
        block_mask = ismember(output_table.Block, baseline_blocks);
    end

    for i = 1:length(measure_vars)
        measure = measure_vars{i};
        norm_col_name = ['norm_' measure];

        % Grand mean baseline for this group across all subjects
        baseline_data = output_table.(measure)(group_mask & block_mask);
        baseline_values = baseline_data(~isnan(baseline_data));

        if isempty(baseline_values)
            fprintf('  Warning: No baseline values for %s %s. Setting norm to NaN.\n', group_label, measure);
            output_table.(norm_col_name)(group_mask) = NaN;
            continue;
        end

        grand_mean = mean(baseline_values);
        n_subjects = length(baseline_values);
        fprintf('  %s %s: grand mean baseline = %.4f (N = %d)\n', group_label, measure, grand_mean, n_subjects);

        if grand_mean == 0
            fprintf('  Warning: Grand mean baseline is zero for %s %s. Setting norm to NaN.\n', group_label, measure);
            output_table.(norm_col_name)(group_mask) = NaN;
            continue;
        end

        output_table.(norm_col_name)(group_mask) = output_table.(measure)(group_mask) / grand_mean;
    end
end

fprintf('Group-mean baseline normalization complete!\n');
end
