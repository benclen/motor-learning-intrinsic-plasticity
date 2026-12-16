function PlotIOCurves(MEP_table, boltzmann_fits, rmt_results, cfg)
%PLOTIOCURVES QC plot: one figure per participant, IO curves for every muscle x block x pulse width
%   Saved to cfg.dirs.qc.tms/io_curves/IO_Curves_<id>_all_blocks.png
    % Set default text interpreter for plots
    set(groot, 'defaultTextInterpreter', 'tex');
    fprintf('\nGenerating IO curve plots...\n');
    
    % Get unique subjects from the Boltzmann fits table
    subjects = unique(boltzmann_fits.Subject);
    
    % Define muscles, pulse widths, and blocks from the config structure
    muscles = cfg.muscles;
    pulseWidths = cfg.tms.pulse_widths;
    blocks = cfg.tms.blocks;
    
    out_dir = fullfile(cfg.dirs.qc.tms, 'io_curves');
    if ~exist(out_dir, 'dir')
        mkdir(out_dir);
    end
    
    % --- Main plotting loop ---
    % Create one figure per subject containing all muscle x block combinations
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
                
                legend_handles = [];
                legend_labels = {};
                
                % Plot data for each pulse width
                for p = 1:length(pulseWidths)
                    pulseWidth = pulseWidths{p};
                    
                    % Filter MEP data for current subject-muscle-block-pulsewidth
                    idx_mep = strcmp(MEP_table.Subject, subject) & ...
                              strcmp(MEP_table.Muscle, muscle) & ...
                              strcmp(MEP_table.Block, block) & ...
                              MEP_table.PulseWidth == str2double(pulseWidth);
                    mep_data = MEP_table(idx_mep, :);
                    
                    % Filter out high background trials
                    if ~isempty(mep_data)
                        valid_idx = ~mep_data.HighBG;
                        mep_data = mep_data(valid_idx, :);
                    end

                    % Apply IO trial exclusions from config
                    if ~isempty(mep_data) && ~isempty(cfg.tms.io_exclusions)
                        for ex = 1:size(cfg.tms.io_exclusions, 1)
                            if strcmp(cfg.tms.io_exclusions{ex, 1}, subject) && ...
                               strcmp(cfg.tms.io_exclusions{ex, 2}, muscle) && ...
                               strcmp(cfg.tms.io_exclusions{ex, 3}, block)
                                mep_data = mep_data(~ismember(mep_data.TrialType, cfg.tms.io_exclusions{ex, 4}), :);
                            end
                        end
                    end
                    
                    % Find corresponding fit data
                    fit_idx = find(strcmp(boltzmann_fits.Subject, subject) & ...
                                   strcmp(boltzmann_fits.Muscle, muscle) & ...
                                   strcmp(boltzmann_fits.Block, block) & ...
                                   boltzmann_fits.PulseWidth == str2double(pulseWidth));
                    
                    if ~isempty(fit_idx) && ~isempty(mep_data)
                        % Get color for this pulse width
                        color_field = ['pw_', pulseWidth];
                        color = cfg.colors.pulse_width.(color_field);
                        
                        % Get fit parameters
                        min_val = boltzmann_fits.min(fit_idx);
                        max_val = boltzmann_fits.max(fit_idx);
                        spread = boltzmann_fits.spread(fit_idx);
                        x50 = boltzmann_fits.x50(fit_idx);
                        
                        % Get RMT value
                        rmt_idx = find(strcmp(rmt_results.Subject, subject) & ...
                                       strcmp(rmt_results.Muscle, muscle) & ...
                                       strcmp(rmt_results.Block, block) & ...
                                       rmt_results.PulseWidth == str2double(pulseWidth));
                        
                        if ~isempty(rmt_idx)
                            rmt = rmt_results.RMT(rmt_idx);
                        else
                            rmt = NaN;
                        end
                        
                        % Plot mean data with error bars
                        [G, unique_powers] = findgroups(mep_data.Power);
                        if ~isempty(G)
                            mean_mep = splitapply(@mean, mep_data.MEPlog, G);
                            sem_mep = splitapply(@(x) std(x)/sqrt(length(x)), mep_data.MEPlog, G);
                            
                            % Plot error bars
                            errorbar(unique_powers, mean_mep, sem_mep, 'o', ...
                                     'Color', color, 'MarkerFaceColor', color, ...
                                     'MarkerEdgeColor', [0.2 0.2 0.2], ...
                                     'LineWidth', 1.5, 'MarkerSize', 6, 'CapSize', 0);
                        end
                        
                        % Plot fitted curve
                        x_range = linspace(0, 100, 100);
                        y_fit = min_val + ((max_val - min_val) ./ (1 + exp((x50 - x_range)/spread)));
                        
                        if isfinite(rmt)
                            h_line = plot(x_range, y_fit, 'Color', color, 'LineWidth', 2);
                            xline(rmt, '--', 'Color', color, 'LineWidth', 1.5);
                        else
                            h_line = plot(x_range, y_fit, '--', 'Color', color, 'LineWidth', 2);
                        end
                        
                        legend_handles(end+1) = h_line;
                        legend_labels{end+1} = sprintf('%s µs', pulseWidth);
                    end
                end
                
                % Customize subplot
                title(sprintf('%s - %s', muscle, block), 'FontWeight', 'bold', 'FontSize', 10);
                if m == length(muscles) % Only add x-label to bottom row
                    xlabel('Stimulator Output (%)');
                end
                if b == 1 % Only add y-label to leftmost column
                    ylabel('MEP Amplitude (log_{10} \muV)');
                end
                
                % Add RMT threshold line
                yline(cfg.tms.rmt_threshold, 'k:', '200\muV', 'LineWidth', 1, 'FontSize', 8);
                
                grid on; box on;
                
                % Add legend only to the first subplot
                if m == 1 && b == 1 && ~isempty(legend_handles)
                    legend(legend_handles, legend_labels, 'Location', 'northwest', 'FontSize', 8);
                end
                
                hold off;
            end
        end
        
        % Add overall title
        sgtitle(sprintf('IO Curves: %s', subject), 'FontWeight', 'bold', 'FontSize', 14);
        
        % Save figure
        saveas(fig, fullfile(out_dir, sprintf('IO_Curves_%s_all_blocks.png', subject)));
        close(fig);
    end
    
    fprintf('\nIO curve plotting complete!\n');
end