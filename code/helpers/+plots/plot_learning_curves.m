function plot_learning_curves(resultsTable, subject_id, trials_dir, epochs_dir, cfg)
%PLOT_LEARNING_CURVES Generate trial-by-trial and epoched learning curves for a subject
%   Inputs:
%       resultsTable - table with all processed trial data
%       subject_id - subject identifier (e.g., 'S1')
%       trials_dir - directory to save trial-by-trial learning curves
%       epochs_dir - directory to save epoched learning curves
%       cfg - configuration struct (from config.m)

% Extract subject data
subj_data = resultsTable(strcmp(resultsTable.SubjectID, subject_id), :);

% Define colors (pastel palette) - dynamically create based on config
colors = struct();
color_values = {[0.8, 0.6, 0.7];      % Pastel pink (baseline)
                [0.6, 0.8, 0.9];      % Pastel blue (practice1)
                [0.7, 0.9, 0.6];      % Pastel green (practice2)
                [0.9, 0.8, 0.5];      % Pastel yellow (practice3)
                [0.9, 0.7, 0.6];      % Pastel orange (retention1)
                [0.9, 0.7, 0.6];      % Same as R1 (retention24_nf)
                [0.9, 0.7, 0.6]};     % Same as R1 (retention24_f)

% Assign colors to block names from config
for i = 1:length(cfg.behaviour.block_names)
    if i <= length(color_values)
        colors.(cfg.behaviour.block_names{i}) = color_values{i};
    end
end

% 1. Generate trial-by-trial learning curve
plot_trial_by_trial(subj_data, subject_id, trials_dir, colors);

% 2. Generate epoched learning curve
plot_epoched_curve(subj_data, subject_id, epochs_dir, colors, cfg);

end

function plot_trial_by_trial(subj_data, subject_id, save_dir, colors)
%PLOT_TRIAL_BY_TRIAL Generate individual trial learning curve

figure('Position', [100, 100, 1000, 600], 'Visible', 'off');

% Only plot baseline and practice trials (trials 1-320)
plot_data = subj_data(subj_data.TrialNumber <= 320, :);

% Plot peak acceleration across trials
plot(plot_data.TrialNumber, plot_data.PeakAccel_ms2, '-', 'LineWidth', 1.5, 'Color', [0.4, 0.4, 0.4]);

hold on;

% Add block boundaries
xline([20.5, 120.5, 220.5], '--', 'LineWidth', 1.5, 'Color', [0.5, 0.5, 0.5]);

% Labels and formatting
xlabel('Trial Number', 'FontSize', 12);
ylabel('Peak Acceleration (m/s²)', 'FontSize', 12);
title(sprintf('Subject %s - Learning Curve (Trial-by-Trial)', subject_id), 'FontSize', 14);
grid on;
set(gca, 'GridAlpha', 0.3);

% Add block labels
y_max = max(plot_data.PeakAccel_ms2);
y_pos = y_max * 0.95;
text(10, y_pos, 'B', 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 12);
text(70, y_pos, 'P1', 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 12);
text(170, y_pos, 'P2', 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 12);
text(270, y_pos, 'P3', 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 12);

% Save figure
filename = sprintf('%s_learning_curve_trials.png', subject_id);
saveas(gcf, fullfile(save_dir, filename));
close(gcf);

end

function plot_epoched_curve(subj_data, subject_id, save_dir, colors, cfg)
%PLOT_EPOCHED_CURVE Generate epoched learning curve with error bars

figure('Position', [100, 100, 1000, 600], 'Visible', 'off');

% Initialize arrays for epoched data
epoch_means = [];
epoch_sems = [];
epoch_x = [];
epoch_colors = [];

x_pos = 1; % Starting x position for epochs

% Process baseline and practice blocks only (first 4 block types)
block_types = cfg.behaviour.block_names(1:4);
color_fields = cfg.behaviour.block_names(1:4);

for i = 1:length(block_types)
    block_data = subj_data(strcmp(subj_data.BlockType, block_types{i}), :);
    
    if isempty(block_data)
        continue;
    end
    
    peak_values = block_data.PeakAccel_ms2;
    
    if strcmp(block_types{i}, cfg.behaviour.block_names{1})
        % Single epoch for baseline and all retention blocks (20 trials each)
        epoch_mean = mean(peak_values);
        epoch_sem = std(peak_values) / sqrt(length(peak_values));
        
        epoch_means(end+1) = epoch_mean;
        epoch_sems(end+1) = epoch_sem;
        epoch_x(end+1) = x_pos;
        epoch_colors(end+1,:) = colors.(color_fields{i});
        
        x_pos = x_pos + 1;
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
            epoch_vals = block_data.PeakAccel_ms2(epoch_mask);

            if ~isempty(epoch_vals)
                epoch_mean = mean(epoch_vals);
                epoch_sem = std(epoch_vals) / sqrt(length(epoch_vals));
            else
                epoch_mean = NaN;
                epoch_sem = NaN;
            end

            epoch_means(end+1) = epoch_mean;
            epoch_sems(end+1) = epoch_sem;
            epoch_x(end+1) = x_pos;
            epoch_colors(end+1,:) = colors.(color_fields{i});

            x_pos = x_pos + 1;
        end
    end
    
    % Add some spacing between blocks (except after the last block)
    if i < length(block_types)
        x_pos = x_pos + 0.5;
    end
end

% Plot epoched data with error bars
hold on;
for i = 1:length(epoch_means)
    errorbar(epoch_x(i), epoch_means(i), epoch_sems(i), 'o', ...
             'MarkerSize', 8, 'MarkerFaceColor', epoch_colors(i,:), ...
             'MarkerEdgeColor', epoch_colors(i,:) * 0.7, ...
             'Color', epoch_colors(i,:) * 0.7, 'LineWidth', 2);
end

% Connect points within practice blocks with lines
practice_starts = [2, 7, 12]; % Start indices for practice blocks
for p = 1:3
    start_idx = practice_starts(p);
    end_idx = start_idx + 4; % 5 epochs per practice block
    
    if end_idx <= length(epoch_x)
        plot(epoch_x(start_idx:end_idx), epoch_means(start_idx:end_idx), ...
             '-', 'Color', epoch_colors(start_idx,:) * 0.8, 'LineWidth', 1.5);
    end
end

% Labels and formatting
xlabel('Epoch', 'FontSize', 12);
ylabel('Peak Acceleration (m/s²)', 'FontSize', 12);
title(sprintf('Subject %s - Learning Curve (Epoched)', subject_id), 'FontSize', 14);
grid on;
set(gca, 'GridAlpha', 0.3);

% Custom x-axis labels: 1 baseline + 5×3 practice = 16 epochs
xtick_labels = {'B', 'P1-1', 'P1-2', 'P1-3', 'P1-4', 'P1-5', ...
                'P2-1', 'P2-2', 'P2-3', 'P2-4', 'P2-5', ...
                'P3-1', 'P3-2', 'P3-3', 'P3-4', 'P3-5'};
set(gca, 'XTick', epoch_x, 'XTickLabel', xtick_labels(1:length(epoch_x)));
xtickangle(45);

% Add vertical lines to separate blocks
block_boundaries = [2, 7, 12]; % Between B/P1, P1/P2, P2/P3
for b = 1:length(block_boundaries)
    idx = block_boundaries(b);
    if length(epoch_x) >= idx
        line_pos = (epoch_x(idx-1) + epoch_x(idx)) / 2;
        xline(line_pos, '--', 'Color', [0.7, 0.7, 0.7], 'LineWidth', 1);
    end
end

% Save figure
filename = sprintf('%s_learning_curve_epochs.png', subject_id);
saveas(gcf, fullfile(save_dir, filename));
close(gcf);

end