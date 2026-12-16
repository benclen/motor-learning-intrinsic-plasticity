function PlotSDTCCurves(SDTC_table, rmt_results, cfg, fs, wvfrms, pw)
%PLOTSDTCCURVES QC plot: one figure per participant, measured RMT and fitted SD curve
%   for every muscle x block (2 rows x 5 columns).
%   Saved to cfg.dirs.qc.tms/sd_curves/SD_curves_<id>_all_blocks.png

fprintf('\nGenerating strength-duration curve plots...\n\n');

% Get unique subjects, muscles, and blocks
subjects = unique(SDTC_table.Subject);
muscles = cfg.muscles;
blocks = cfg.tms.blocks;

sdcurves_dir = fullfile(cfg.dirs.qc.tms, 'sd_curves');
if ~exist(sdcurves_dir, 'dir')
    mkdir(sdcurves_dir);
end

% Process each subject
for s = 1:length(subjects)
    subject = subjects{s};
    
    % Create figure with subplots (2 muscles x 5 blocks = 10 subplots)
    fig = figure('Visible', cfg.tms.fig.visibility, 'Position', [100, 100, 1800, 800]);
    
    % Set up subplot arrangement: 2 rows (muscles) x 5 columns (blocks)
    for m = 1:length(muscles)
        muscle = muscles{m};
        
        for b = 1:length(blocks)
            block = blocks{b};
            
            % Calculate subplot position (muscle = row, block = column)
            subplot_idx = (m-1) * length(blocks) + b;
            subplot(length(muscles), length(blocks), subplot_idx);
            hold on;
            
            % Filter SDTC data for current subject-muscle-block
            current_sdtc = SDTC_table(strcmp(SDTC_table.Subject, subject) & ...
                                      strcmp(SDTC_table.Muscle, muscle) & ...
                                      SDTC_table.Block == block, :);
            
            % Filter RMT data for current subject-muscle-block
            current_rmt = rmt_results(strcmp(rmt_results.Subject, subject) & ...
                                      strcmp(rmt_results.Muscle, muscle) & ...
                                      strcmp(rmt_results.Block, block), :);
            
            % Check if data exists for this combination
            if ~isempty(current_rmt)
                % Plot the actual RMT data points
                plot(current_rmt.PulseWidth, current_rmt.RMT, ...
                     'LineStyle', 'none', ...
                     'Marker', 'o', ...
                     'MarkerSize', 6, ...
                     'MarkerFaceColor', [0 0.4470 0.7410], ... % Blue color
                     'MarkerEdgeColor', 'k', ...
                     'DisplayName', 'RMT Data');
                
                % Plot the fitted SDTC curve if the fit was successful
                has_sdtc_fit = ~isempty(current_sdtc) && current_sdtc.FitSuccess;
                
                if has_sdtc_fit
                    % Get membrane time constant and rheobase from the fit
                    tau_m = current_sdtc.SDTC / 1e6; % Convert from µs to s
                    mt_b = current_sdtc.Rheobase;
                    
                    % Use the same modeling approach as in estTimeConstant to generate the fitted curve
                    b_coeff = 1/(1+2*tau_m*fs).*[1 1];
                    a_coeff = [1 (1-2*tau_m*fs)/(1+2*tau_m*fs)];
                    
                    model_values = zeros(1, length(pw));
                    for i = 1:length(pw)
                        filter_response = filter(b_coeff, a_coeff, wvfrms(:, i));
                        max_response = max(filter_response);
                        model_values(i) = mt_b / max_response;
                    end
                    
                    % Plot the fitted curve
                    plot(pw, model_values, ...
                         'LineStyle', '-', ...
                         'Color', [0.8500 0.3250 0.0980], ... % Orange color
                         'LineWidth', 2, ...
                         'DisplayName', 'Fitted Curve');
                    
                    % Add text annotation with SDTC and Rheobase values
                    sdtc_text = sprintf('SDTC: %.1f µs\nRheobase: %.1f%% MSO', ...
                                      current_sdtc.SDTC, current_sdtc.Rheobase);
                    text(0.98, 0.98, sdtc_text, 'Units', 'normalized', ...
                         'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', ...
                         'FontSize', 8, 'BackgroundColor', 'white', ...
                         'EdgeColor', 'black', 'Margin', 2);
                end
                
                % Set axis limits with some padding
                xlim([min(current_rmt.PulseWidth) * 0.8, max(current_rmt.PulseWidth) * 1.1]);
                if ~isempty(current_rmt.RMT)
                    y_min = max(min(current_rmt.RMT) * 0.9, 0); % Ensure y-axis doesn't go below 0
                    y_max = max(current_rmt.RMT) * 1.1;
                    ylim([y_min, y_max]);
                end
            else
                % No data available - create empty plot with message
                text(0.5, 0.5, 'No Data', 'HorizontalAlignment', 'center', ...
                     'VerticalAlignment', 'middle', 'FontSize', 12, ...
                     'Units', 'normalized');
                xlim([0 1]);
                ylim([0 1]);
            end
            
            % Customize subplot
            title(sprintf('%s - %s', muscle, block), 'FontWeight', 'bold', 'FontSize', 10);
            if m == length(muscles) % Only add x-label to bottom row
                xlabel('Pulse Width (µs)');
            end
            if b == 1 % Only add y-label to leftmost column
                ylabel('RMT (% MSO)');
            end
            
            grid on;
            
            % Add legend only to the first subplot with data
            if m == 1 && b == 1 && ~isempty(current_rmt)
                legend('Location', 'southwest', 'FontSize', 8);
            end
            
            hold off;
        end
    end
    
    % Add overall title
    sgtitle(sprintf('Strength-Duration Curves: %s', subject), 'FontWeight', 'bold', 'FontSize', 14);
    
    % Save figure
    fig_filename = fullfile(sdcurves_dir, sprintf('SD_curves_%s_all_blocks.png', subject));
    print(fig, fig_filename, cfg.tms.fig.format, sprintf('-r%d', cfg.tms.fig.dpi));
    
    % Close figure
    close(fig);
end

fprintf('\nStrength-duration curve plots generated!\n');
end