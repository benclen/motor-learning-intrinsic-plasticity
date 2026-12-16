function output_table = CalculateRelativeChanges(input_table, grouping_vars, measure_vars, baseline_blocks)
%% CALCULATERELATIVECHANGES Calculate percentage and normalized changes from baseline
% 
% Calculates percentage and normalized changes from baseline (average of PRE1 and PRE2)
% for specified measures, grouped by specified variables.
%
% INPUTS:
%   input_table    - Table with data to process
%   grouping_vars  - Cell array of column names to group by (e.g., {'Subject', 'Muscle', 'PulseWidth'})
%   measure_vars   - Cell array of measure column names (e.g., {'RMT'} or {'SDTC', 'Rheobase'})
%   baseline_blocks - Cell array of baseline block names (e.g., {'PRE1', 'PRE2'})
%
% OUTPUT:
%   output_table   - Input table with added change columns (pct_* and norm_*)
%
% Formulas: 
%   pct_change = ((current - baseline) / baseline) * 100
%   norm_change = current / baseline
% If either baseline block is missing, changes are set to NaN

% Copy input table to output table
output_table = input_table;

% Initialize new columns for percentage changes and normalized values
for i = 1:length(measure_vars)
    measure = measure_vars{i};
    pct_col_name = ['pct_' measure];
    norm_col_name = ['norm_' measure];
    output_table.(pct_col_name) = NaN(height(output_table), 1);
    output_table.(norm_col_name) = NaN(height(output_table), 1);
end

% Get unique combinations of grouping variables
groups = unique(output_table(:, grouping_vars), 'rows');

fprintf('Calculating relative changes for %d groups...\n', height(groups));

% Process each group
for g = 1:height(groups)
    % Create logical index for current group
    group_idx = true(height(output_table), 1);
    for v = 1:length(grouping_vars)
        var_name = grouping_vars{v};
        if iscell(output_table.(var_name))
            % String/cell comparison
            group_idx = group_idx & strcmp(output_table.(var_name), groups.(var_name){g});
        else
            % Numeric comparison
            group_idx = group_idx & (output_table.(var_name) == groups.(var_name)(g));
        end
    end
    
    % Get subset of data for this group
    group_data = output_table(group_idx, :);
    
    % Calculate percentage and normalized changes for each measure
    for i = 1:length(measure_vars)
        measure = measure_vars{i};
        pct_col_name = ['pct_' measure];
        norm_col_name = ['norm_' measure];
        
        % Extract baseline values
        baseline_values = [];
        for b = 1:length(baseline_blocks)
            baseline_block = baseline_blocks{b};
            % Handle both categorical and cell/string Block types
            if iscategorical(group_data.Block)
                baseline_idx = group_data.Block == baseline_block;
            else
                baseline_idx = strcmp(group_data.Block, baseline_block);
            end
            if any(baseline_idx)
                baseline_value = group_data.(measure)(baseline_idx);
                if length(baseline_value) == 1
                    baseline_values = [baseline_values, baseline_value];
                end
            end
        end
        
        % Calculate mean baseline
        if length(baseline_values) == length(baseline_blocks) && all(~isnan(baseline_values))
            % Both baseline values are present and valid
            mean_baseline = mean(baseline_values);
            
            % Calculate changes for all rows in this group
            if mean_baseline ~= 0  % Avoid division by zero
                current_values = group_data.(measure);
                
                % Percentage change: ((current - baseline) / baseline) * 100
                pct_changes = ((current_values - mean_baseline) / mean_baseline) * 100;
                
                % Normalized values: current / baseline
                norm_changes = current_values / mean_baseline;
                
                % Store changes in output table
                output_table.(pct_col_name)(group_idx) = pct_changes;
                output_table.(norm_col_name)(group_idx) = norm_changes;
            else
                % Baseline is zero - set changes to NaN
                output_table.(pct_col_name)(group_idx) = NaN;
                output_table.(norm_col_name)(group_idx) = NaN;
            end
        else
            % Missing baseline data - set changes to NaN
            output_table.(pct_col_name)(group_idx) = NaN;
            output_table.(norm_col_name)(group_idx) = NaN;
            
            % Create group identifier string for warning
            group_str = '';
            for v = 1:length(grouping_vars)
                var_name = grouping_vars{v};
                if iscell(groups.(var_name))
                    val_str = groups.(var_name){g};
                else
                    val_str = num2str(groups.(var_name)(g));
                end
                if v > 1
                    group_str = [group_str ', '];
                end
                group_str = [group_str var_name '=' val_str];
            end
            
            fprintf('Warning: Missing baseline data for %s measure %s (%s). Setting changes to NaN.\n', ...
                    group_str, measure, strjoin(baseline_blocks, '+'));
        end
    end
end

fprintf('Percentage and normalized change calculations complete!\n');
end