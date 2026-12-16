function collapsed = collapsePostBlocks(inputTable, muscles, baselineBlock)
%COLLAPSEPOSTBLOCKS Average POST1-3 into a single POST row per subject/muscle
%
% INPUTS:
%   inputTable    - Long-format table with Subject, Block, Muscle columns
%   muscles       - Cell array of muscle names (e.g., {'ADM', 'APB'})
%   baselineBlock - Name of the baseline block to keep (e.g., 'BASELINE', 'PRE1', 'PRE2')
%
% OUTPUT:
%   collapsed - Table with one baseline row and one POST row per subject/muscle

    post_blocks = {'POST1', 'POST2', 'POST3'};
    subjects = unique(inputTable.Subject);
    numeric_cols = inputTable.Properties.VariableNames( ...
        varfun(@isnumeric, inputTable, 'OutputFormat', 'uniform'));

    collapsed_rows = cell(length(subjects) * length(muscles) * 2, 1);
    row_idx = 0;

    for mi = 1:length(muscles)
        muscle = muscles{mi};
        muscle_data = inputTable(strcmp(inputTable.Muscle, muscle), :);

        for s = 1:length(subjects)
            subj = subjects{s};
            subj_data = muscle_data(strcmp(muscle_data.Subject, subj), :);

            % Keep baseline row as-is
            bl_row = subj_data(strcmp(subj_data.Block, baselineBlock), :);
            if ~isempty(bl_row)
                row_idx = row_idx + 1;
                collapsed_rows{row_idx} = bl_row(1, :);
            end

            % Average POST blocks into single POST row
            post_rows = subj_data(ismember(subj_data.Block, post_blocks), :);
            if ~isempty(post_rows)
                post_row = post_rows(1, :);
                post_row.Block = {'POST'};
                for nc = 1:length(numeric_cols)
                    col = numeric_cols{nc};
                    post_row.(col) = mean(post_rows.(col), 'omitnan');
                end
                row_idx = row_idx + 1;
                collapsed_rows{row_idx} = post_row;
            end
        end
    end

    collapsed = vertcat(collapsed_rows{1:row_idx});
end
