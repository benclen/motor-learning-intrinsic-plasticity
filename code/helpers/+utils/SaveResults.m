function SaveResults(data_to_save, out_dir)
%SAVERESULTS Save each field of a struct as its own .mat file (and .csv if a table)
%
%   utils.SaveResults(struct('MEP_table', MEP_table, 'RMT_table', RMT_table), out_dir)
%
%   writes out_dir/MEP_table.mat (variable MEP_table) and out_dir/MEP_table.csv, etc.

field_names = fieldnames(data_to_save);
for i = 1:numel(field_names)
    var_name = field_names{i};
    data = data_to_save.(var_name);

    save_var = struct(var_name, data);
    save(fullfile(out_dir, [var_name '.mat']), '-struct', 'save_var');

    if istable(data)
        writetable(data, fullfile(out_dir, [var_name '.csv']));
    end
    fprintf('  Saved %s\n', fullfile(out_dir, [var_name '.mat']));
end
end
