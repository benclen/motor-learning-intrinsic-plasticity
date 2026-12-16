function epoched_table = extract_epoched_data(resultsTable, cfg)
%EXTRACT_EPOCHED_DATA Extract epoched data (means and SEMs) for all subjects
%   Input:
%       resultsTable - table with all processed trial data
%       cfg - configuration struct (from config.m)
%   Output:
%       epoched_table - table with epoched data for all subjects and blocks

% Initialize storage
all_epoched_data = [];

% Filter out excluded trials (QualityFlag == 0)
if ismember('QualityFlag', resultsTable.Properties.VariableNames)
    n_excluded = sum(resultsTable.QualityFlag == 0);
    if n_excluded > 0
        fprintf('  Excluding %d flagged trials from epoching.\n', n_excluded);
    end
    resultsTable = resultsTable(resultsTable.QualityFlag == 1, :);
end

% Get unique subjects
subjects = unique(resultsTable.SubjectID);

for s = 1:length(subjects)
    subject_id = subjects{s};
    
    % Extract subject data
    subj_data = resultsTable(strcmp(resultsTable.SubjectID, subject_id), :);
    
    epoch_counter = 1;
    
    % Process each block type using config
    block_types = cfg.behaviour.block_names;
    
    for i = 1:length(block_types)
        block_data = subj_data(strcmp(subj_data.BlockType, block_types{i}), :);
        
        if isempty(block_data)
            continue;
        end
        
        peak_values = block_data.PeakAccel_ms2;
        
        if strcmp(block_types{i}, cfg.behaviour.block_names{1}) || strcmp(block_types{i}, cfg.behaviour.block_names{5}) || strcmp(block_types{i}, cfg.behaviour.block_names{6}) || strcmp(block_types{i}, cfg.behaviour.block_names{7})
            % Single epoch for baseline and all retention blocks (20 trials each)
            epoch_mean = mean(peak_values);
            epoch_sem = std(peak_values) / sqrt(length(peak_values));
            
            % Store data
            epoch_data.SubjectID = subject_id;
            epoch_data.BlockType = block_types{i};
            epoch_data.EpochNumber = epoch_counter;
            epoch_data.EpochLabel = get_epoch_label(block_types{i}, 1, cfg);
            epoch_data.Mean_PeakAccel_ms2 = epoch_mean;
            epoch_data.SEM_PeakAccel_ms2 = epoch_sem;
            epoch_data.N_Trials = length(peak_values);
            
            % Append to results
            if isempty(all_epoched_data)
                all_epoched_data = epoch_data;
            else
                all_epoched_data(end+1) = epoch_data;
            end
            
            epoch_counter = epoch_counter + 1;
            
        else
            % Practice blocks: 5 epochs of 20 trials each
            % Bin by BlockTrialNumber so excluded trials stay in the correct epoch
            n_epochs = 5;
            epoch_size = 20;

            for epoch = 1:n_epochs
                bin_start = (epoch-1) * epoch_size + 1;
                bin_end = epoch * epoch_size;

                epoch_mask = block_data.BlockTrialNumber >= bin_start & ...
                             block_data.BlockTrialNumber <= bin_end;
                epoch_data_vals = block_data.PeakAccel_ms2(epoch_mask);

                if ~isempty(epoch_data_vals)
                    epoch_mean = mean(epoch_data_vals);
                    epoch_sem = std(epoch_data_vals) / sqrt(length(epoch_data_vals));
                else
                    epoch_mean = NaN;
                    epoch_sem = NaN;
                end

                % Always store epoch to maintain fixed structure
                epoch_data.SubjectID = subject_id;
                epoch_data.BlockType = block_types{i};
                epoch_data.EpochNumber = epoch_counter;
                epoch_data.EpochLabel = get_epoch_label(block_types{i}, epoch, cfg);
                epoch_data.Mean_PeakAccel_ms2 = epoch_mean;
                epoch_data.SEM_PeakAccel_ms2 = epoch_sem;
                epoch_data.N_Trials = sum(epoch_mask);

                % Append to results
                if isempty(all_epoched_data)
                    all_epoched_data = epoch_data;
                else
                    all_epoched_data(end+1) = epoch_data;
                end

                epoch_counter = epoch_counter + 1;
            end
        end
    end
end

% Convert to table
epoched_table = struct2table(all_epoched_data);

end

function label = get_epoch_label(block_type, epoch_num, cfg)
%GET_EPOCH_LABEL Generate epoch label for display
    % Find block index and use corresponding code
    block_idx = find(strcmp(cfg.behaviour.block_names, block_type));
    if ~isempty(block_idx)
        block_code = cfg.behaviour.block_codes{block_idx};
        if strcmp(block_type, cfg.behaviour.block_names{1}) || strcmp(block_type, cfg.behaviour.block_names{5}) || strcmp(block_type, cfg.behaviour.block_names{6}) || strcmp(block_type, cfg.behaviour.block_names{7})  % baseline or retention blocks
            label = block_code;
        else  % practice blocks
            label = sprintf('%s-%d', block_code, epoch_num);
        end
    else
        label = 'Unknown';
    end
end