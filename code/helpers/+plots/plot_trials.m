function plot_trials(data, fs, pos_peak, pos_peak_time, neg_peak, neg_peak_time, ...
                    subject_id, trial_num, block_code, save_path, gravity)
%PLOT_TRIALS Create and save individual trial plots
%   Inputs:
%       data - baseline-corrected acceleration data (g-force)
%       fs - sampling frequency (Hz)
%       pos_peak - positive peak value (g-force)
%       pos_peak_time - time of positive peak (seconds)
%       neg_peak - negative peak value (g-force)
%       neg_peak_time - time of negative peak (seconds)
%       subject_id - subject identifier
%       trial_num - trial number (1-340)
%       block_code - block code for filename (B, P1, P2, P3, R)
%       save_path - path to save figure
%       gravity - gravitational constant for conversion to m/s^2

% Create time vector
t = (0:length(data)-1) / fs;

% Convert data to m/s^2 for plotting
data_ms2 = data * gravity;
pos_peak_ms2 = pos_peak * gravity;
neg_peak_ms2 = neg_peak * gravity;

% Create figure
figure('Position', [100, 100, 800, 600], 'Visible', 'off');

% Plot acceleration data
plot(t, data_ms2, 'b-', 'LineWidth', 1.5);
hold on;

% Mark peaks with horizontal lines
plot([0, t(end)], [pos_peak_ms2, pos_peak_ms2], 'r--', 'LineWidth', 1);
plot([0, t(end)], [neg_peak_ms2, neg_peak_ms2], 'g--', 'LineWidth', 1);

% Add markers at peak locations
plot(pos_peak_time, pos_peak_ms2, 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
plot(neg_peak_time, neg_peak_ms2, 'go', 'MarkerSize', 8, 'MarkerFaceColor', 'g');

% Add peak value text
text(pos_peak_time + 0.05, pos_peak_ms2, ...
     sprintf('Peak: %.1f m/s²', pos_peak_ms2), ...
     'Color', 'r', 'FontWeight', 'bold');

% Labels and title
xlabel('Time (s)');
ylabel('Acceleration (m/s²)');
title(sprintf('Subject %s - Trial %d', subject_id, trial_num));
grid on;

% Add legend
legend('Acceleration', 'Positive Peak', 'Negative Peak', 'Location', 'best');

% Save figure
filename = sprintf('%s_%s_trial%03d.png', subject_id, block_code, trial_num);
full_path = fullfile(save_path, filename);
saveas(gcf, full_path);

% Close figure to save memory
close(gcf);

end
