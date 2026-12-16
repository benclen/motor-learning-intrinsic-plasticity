function baselinedTable = computeBaselineAverage(inputTable, baselineBlocks, baselineLabel, keepOriginal, groupCols)
    %COMPUTEBASELINEAVERAGE Compute mean of baseline blocks and add as new BASELINE block
    %
    % INPUTS:
    %   inputTable     - Table with Subject, Block, Muscle, and measurement columns
    %   baselineBlocks - Cell array of block names to average (e.g., {'PRE1', 'PRE2'})
    %   baselineLabel  - String label for the new baseline level (default: 'BASELINE')
    %   keepOriginal   - Logical flag to keep original baseline blocks (default: true)
    %                    If true: adds BASELINE block alongside PRE1, PRE2, etc.
    %                    If false: replaces PRE1, PRE2 with BASELINE block
    %   groupCols      - Cell array of column names defining the grouping (default: {'Subject','Muscle'})
    %                    Add 'PulseWidth' (or other columns) when data has additional grouping dimensions.
    %
    % OUTPUTS:
    %   baselinedTable - Table with BASELINE block added (and optionally original blocks kept)
    %
    % EXAMPLES:
    %   % Add BASELINE block while keeping PRE1 and PRE2 (Subject x Muscle grouping)
    %   baselinedTable = computeBaselineAverage(SDTC_table, {'PRE1', 'PRE2'}, 'BASELINE', true);
    %
    %   % Same but also grouped by PulseWidth (e.g. MEP data)
    %   baselinedTable = computeBaselineAverage(MEP_summary, {'PRE1', 'PRE2'}, 'BASELINE', true, {'Subject','Muscle','PulseWidth'});

    if nargin < 3 || isempty(baselineLabel)
        baselineLabel = 'BASELINE';
    end

    if nargin < 4
        keepOriginal = true;  % Default: keep original baseline blocks
    end

    if nargin < 5 || isempty(groupCols)
        groupCols = {'Subject', 'Muscle'};
    end

    % Get all unique combinations of groupCols
    groupData = inputTable(:, groupCols);
    [groupCombos, ~, ~] = unique(groupData, 'rows', 'stable');

    % Get all blocks that are NOT in baselineBlocks
    allBlocks = unique(inputTable.Block);
    nonBaselineBlocks = setdiff(allBlocks, baselineBlocks, 'stable');

    % Get all column names (to preserve all columns in output)
    allCols = inputTable.Properties.VariableNames;

    % Identify numeric columns (excluding groupCols and Block)
    excludeCols = [groupCols, {'Block'}];
    numericCols = {};
    for i = 1:length(allCols)
        colName = allCols{i};
        if ~ismember(colName, excludeCols) && isnumeric(inputTable.(colName))
            numericCols{end+1} = colName;
        end
    end

    % Initialize cell array to collect rows
    newRows = {};

    % Build block filters once (reused per group)
    if iscategorical(inputTable.Block)
        block_filter = false(height(inputTable), 1);
        for b = 1:length(baselineBlocks)
            block_filter = block_filter | (inputTable.Block == baselineBlocks{b});
        end
        nonblock_filter = false(height(inputTable), 1);
        for nb = 1:length(nonBaselineBlocks)
            nonblock_filter = nonblock_filter | (inputTable.Block == nonBaselineBlocks{nb});
        end
    else
        block_filter = ismember(inputTable.Block, baselineBlocks);
        nonblock_filter = ismember(inputTable.Block, nonBaselineBlocks);
    end

    % Process each unique group combination
    for g = 1:height(groupCombos)
        % Build row mask for this group
        groupMask = true(height(inputTable), 1);
        groupLabel = '';
        for c = 1:length(groupCols)
            col = groupCols{c};
            val = groupCombos.(col)(g);
            if isnumeric(val) || islogical(val)
                groupMask = groupMask & (inputTable.(col) == val);
                groupLabel = [groupLabel sprintf('%s=%g ', col, val)]; %#ok<AGROW>
            else
                if iscell(val), val = val{1}; end
                groupMask = groupMask & strcmp(inputTable.(col), val);
                groupLabel = [groupLabel sprintf('%s=%s ', col, val)]; %#ok<AGROW>
            end
        end

        baselineRows = inputTable(groupMask & block_filter, :);

        if isempty(baselineRows)
            warning('No baseline data found for %s', strtrim(groupLabel));
            continue;
        end

        % If keeping original blocks, add PRE1, PRE2, etc. first
        if keepOriginal
            for b = 1:height(baselineRows)
                newRows{end+1} = baselineRows(b, :); %#ok<AGROW>
            end
        end

        % Create new baseline row by averaging numeric columns
        newRow = baselineRows(1, :); % Start with first baseline row as template
        newRow.Block = categorical({baselineLabel});

        % Average all numeric columns
        for c = 1:length(numericCols)
            colName = numericCols{c};
            newRow.(colName) = mean(baselineRows.(colName), 'omitnan');
        end

        % Add averaged baseline row to collection
        newRows{end+1} = newRow; %#ok<AGROW>

        % Add all non-baseline blocks for this group
        nonBaselineRows = inputTable(groupMask & nonblock_filter, :);
        for p = 1:height(nonBaselineRows)
            newRows{end+1} = nonBaselineRows(p, :); %#ok<AGROW>
        end
    end

    % Concatenate all rows into final table
    if isempty(newRows)
        error('No data found to create baseline-averaged table');
    end

    baselinedTable = vertcat(newRows{:});

    % Reorder Block levels appropriately
    if iscategorical(baselinedTable.Block)
        if keepOriginal
            % Order: PRE1, PRE2, BASELINE, POST1, POST2, POST3, ...
            % Ensure all are row vectors (1xN) for proper concatenation
            baseline_cells = cellstr(baselineBlocks(:)');  % Force row vector
            nonbaseline_cells = cellstr(nonBaselineBlocks(:)');  % Force row vector
            newOrder = [baseline_cells, {baselineLabel}, nonbaseline_cells];
        else
            % Order: BASELINE, POST1, POST2, POST3, ...
            nonbaseline_cells = cellstr(nonBaselineBlocks(:)');  % Force row vector
            newOrder = [{baselineLabel}, nonbaseline_cells];
        end
        baselinedTable.Block = reordercats(baselinedTable.Block, newOrder);
    end

    if keepOriginal
        fprintf('Added BASELINE block (averaged from %s): %d rows total\n', ...
                strjoin(baselineBlocks, '+'), height(baselinedTable));
    else
        fprintf('Created baseline-averaged table: %d rows (from %d original rows)\n', ...
                height(baselinedTable), height(inputTable));
    end
end
