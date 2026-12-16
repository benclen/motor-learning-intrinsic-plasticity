function timecourse(summary_table, config, measure, opts)
%% TIMECOURSE Time-course line plot with mean±SEM per muscle
%
% Plots BASELINE + POST1/POST2/POST3 on a categorical x-axis (default).
% Block layout can be overridden via opts fields.
%
% INPUTS:
%   summary_table - Long-format table with Subject, Muscle, Block, and measure column
%   config        - Configuration structure (must have muscle_colors)
%   measure       - String column name (e.g., 'norm_SDTC', 'norm_MEPAmplitude')
%   opts          - Struct with fields:
%       .ylabel          - Y-axis label
%       .filename        - Output filename (without extension)
%       .output_dir      - Directory to save figure
%       .reference_line  - (Optional) value for horizontal dashed reference line
%       .fig_width       - (Optional) figure width in cm (default: 10)
%       .fig_height      - (Optional) figure height in cm (default: 7)
%       .blocks          - (Optional) cell array of block names to plot
%       .x_positions     - (Optional) numeric x positions for each block
%       .tick_labels     - (Optional) cell array of x-axis tick labels
%       .x_lim           - (Optional) [min max] for x-axis
%       .intervention_x  - (Optional) [x1 x2] for intervention shading region
%       .ylim            - (Optional) [min max] for y-axis
%       .overlay_data    - (Optional) second table to overlay as dashed lines with open markers
%       .overlay_measure - (Optional) column name in overlay_data (defaults to measure)
%       .jitter          - (Optional) x-offset to separate ADM/APB (default: 0)
%       .show_individual - (Optional) plot individual subject dots offset from mean (default: false)

arguments
    summary_table table
    config struct
    measure string
    opts struct
end

% Figure dimensions
fig_width = 7;
fig_height = 7;
if isfield(opts, 'fig_width'), fig_width = opts.fig_width; end
if isfield(opts, 'fig_height'), fig_height = opts.fig_height; end

% X-axis layout (defaults to BASELINE version, overridable via opts)
if isfield(opts, 'blocks')
    blocks = opts.blocks;
    x_pos = opts.x_positions;
    tick_labels = opts.tick_labels;
    x_lim = opts.x_lim;
    intervention_x = opts.intervention_x;
else
    blocks      = {'BASELINE', 'POST1', 'POST2', 'POST3'};
    x_pos       = [1, 2.22, 3.22, 4.22];
    tick_labels = {'Pre', '5min', '30min', '60min'};
    x_lim       = [0.5, 4.72];
    intervention_x = [1.2, 2.02];
end

% Convert Block to string for consistent filtering
if iscategorical(summary_table.Block)
    summary_table.Block = string(summary_table.Block);
end

% Filter for valid fits (only if FitSuccess column exists)
if ismember('FitSuccess', summary_table.Properties.VariableNames)
    summary_table = summary_table(summary_table.FitSuccess == 1, :);
end

% Filter for specified blocks
summary_table = summary_table(ismember(summary_table.Block, blocks), :);

if isempty(summary_table)
    warning('No valid data for timecourse plot: %s', opts.filename);
    return;
end

% Colors (opts.colors overrides config.muscle_colors)
muscles = {'ADM', 'APB'};
if isfield(opts, 'colors')
    col = opts.colors;
else
    col = struct('ADM', config.muscle_colors.ADM, 'APB', config.muscle_colors.APB);
end

figure('Units', 'centimeters', 'Position', [0 0 fig_width fig_height], ...
       'Color', 'w', 'Visible', 'off');
hold on;

% Jitter: APB left, ADM right
jitter = 0;
if isfield(opts, 'jitter'), jitter = opts.jitter; end
jitter_sign = struct('APB', -1, 'ADM', 1);

% Individual subject dots
show_individual = false;
if isfield(opts, 'show_individual'), show_individual = opts.show_individual; end
individual_offset = 0.1;

% Mean ± SEM per muscle
for m = 1:2
    muscle = muscles{m};
    mean_vals = NaN(1, length(blocks));
    sem_vals = NaN(1, length(blocks));

    for t = 1:length(blocks)
        idx = strcmp(summary_table.Muscle, muscle) & ...
              strcmp(summary_table.Block, blocks{t});
        vals = summary_table.(measure)(idx);
        vals = vals(~isnan(vals));
        if ~isempty(vals)
            mean_vals(t) = mean(vals);
            sem_vals(t) = std(vals) / sqrt(length(vals));
        end
    end

    valid = ~isnan(mean_vals);
    x_jittered = x_pos + jitter * jitter_sign.(muscle);
    if any(valid)
        marker = 'o';
        % Connecting line
        plot(x_jittered(valid), mean_vals(valid), ...
            'Color', col.(muscle), 'LineWidth', 1, ...
            'HandleVisibility', 'off');
        % Error bars (transparent, thin)
        eb = errorbar(x_jittered(valid), mean_vals(valid), sem_vals(valid), ...
            'LineStyle', 'none', 'Color', col.(muscle), 'LineWidth', 0.75, ...
            'Marker', 'none', 'CapSize', 0, 'HandleVisibility', 'off');
        % Markers (full opacity)
        plot(x_jittered(valid), mean_vals(valid), ...
            'LineStyle', 'none', 'Color', col.(muscle), ...
            'Marker', marker, 'MarkerSize', 4, ...
            'MarkerFaceColor', col.(muscle), ...
            'HandleVisibility', 'off');

        % Individual subject dots (offset outward from mean)
        if show_individual
            dot_offset = jitter_sign.(muscle) * (jitter + individual_offset);
            for t = 1:length(blocks)
                idx = strcmp(summary_table.Muscle, muscle) & ...
                      strcmp(summary_table.Block, blocks{t});
                subj_vals = summary_table.(measure)(idx);
                subj_vals = subj_vals(~isnan(subj_vals));
                if ~isempty(subj_vals)
                    dot_x = repmat(x_pos(t) + dot_offset, size(subj_vals));
                    scatter(dot_x, subj_vals, 8, col.(muscle), 'filled', ...
                        'MarkerFaceAlpha', 0.45, 'HandleVisibility', 'off');
                end
            end
        end
    end
end

% Overlay: sensitivity analysis data (dashed lines, open markers)
if isfield(opts, 'overlay_data') && ~isempty(opts.overlay_data)
    overlay_table = opts.overlay_data;
    if iscategorical(overlay_table.Block)
        overlay_table.Block = string(overlay_table.Block);
    end
    overlay_table = overlay_table(ismember(overlay_table.Block, blocks), :);
    if isfield(opts, 'overlay_measure')
        ov_measure = opts.overlay_measure;
    else
        ov_measure = measure;
    end

    for m = 1:2
        muscle = muscles{m};
        ov_mean = NaN(1, length(blocks));
        ov_sem = NaN(1, length(blocks));
        for t = 1:length(blocks)
            idx = strcmp(overlay_table.Muscle, muscle) & ...
                  strcmp(overlay_table.Block, blocks{t});
            vals = overlay_table.(ov_measure)(idx);
            vals = vals(~isnan(vals));
            if ~isempty(vals)
                ov_mean(t) = mean(vals);
                ov_sem(t) = std(vals) / sqrt(length(vals));
            end
        end

        valid = ~isnan(ov_mean);
        x_jittered_ov = x_pos + jitter * jitter_sign.(muscle);
        if any(valid)
            if strcmp(muscle, 'ADM'), marker = 'd'; else, marker = 'o'; end
            line_col = [col.(muscle), 0.3];
            ov_x = x_jittered_ov(valid);
            % Dashed connecting line
            plot(ov_x, ov_mean(valid), '--', ...
                'Color', line_col, 'LineWidth', 1, ...
                'HandleVisibility', 'off');
            % Error bars
            errorbar(ov_x, ov_mean(valid), ov_sem(valid), ...
                'LineStyle', 'none', 'Color', line_col, 'LineWidth', 0.75, ...
                'Marker', 'none', 'CapSize', 0, 'HandleVisibility', 'off');
            % Open markers
            plot(ov_x, ov_mean(valid), ...
                'LineStyle', 'none', 'Color', col.(muscle), ...
                'Marker', marker, 'MarkerSize', 4, ...
                'MarkerFaceColor', 'w', 'LineWidth', 0.75, ...
                'HandleVisibility', 'off');
        end
    end
end

% Apply fixed y-axis limits if specified
if isfield(opts, 'ylim') && ~isempty(opts.ylim)
    ylim(opts.ylim);
end

% Intervention shading
yl = ylim;
h_fill = fill([intervention_x(1) intervention_x(2) intervention_x(2) intervention_x(1)], ...
              [yl(1) yl(1) yl(2) yl(2)], ...
              [0.9 0.9 0.9], 'FaceAlpha', 0.55, 'EdgeColor', 'none', ...
              'HandleVisibility', 'off');
h_edge1 = xline(intervention_x(1), '--', 'Color', [0.3 0.3 0.3], 'LineWidth', 0.5, 'HandleVisibility', 'off');
h_edge2 = xline(intervention_x(2), '--', 'Color', [0.3 0.3 0.3], 'LineWidth', 0.5, 'HandleVisibility', 'off');
uistack(h_edge1, 'bottom'); uistack(h_edge2, 'bottom');
uistack(h_fill, 'bottom');

% Reference line (behind data, above shading)
if isfield(opts, 'reference_line') && ~isempty(opts.reference_line)
    h_ref = yline(opts.reference_line, '--', 'Color', 'k', 'LineWidth', 0.5);
    uistack(h_ref, 'bottom');
    uistack(h_fill, 'bottom');
end

% Formatting
set(gca, 'FontName', 'Arial', 'FontSize', 6, 'LineWidth', 0.5, 'TickDir', 'out', 'Layer', 'top');
ylabel(opts.ylabel, 'FontName', 'Arial', 'FontSize', 7);
xlim(x_lim);
set(gca, 'XTick', x_pos, 'XTickLabel', tick_labels);
box off;
grid off;

% Legend
if isfield(opts, 'legend_location')
    h_apb = plot(NaN, NaN, 'o', 'MarkerSize', 4, 'MarkerFaceColor', col.APB, ...
        'Color', col.APB, 'DisplayName', 'Apb');
    h_adm = plot(NaN, NaN, 'o', 'MarkerSize', 4, 'MarkerFaceColor', col.ADM, ...
        'Color', col.ADM, 'DisplayName', 'Adm');
    lg = legend([h_apb, h_adm], 'Location', opts.legend_location);
    lg.FontName = 'Arial'; lg.FontSize = 8; lg.Box = 'off';
    lg.ItemTokenSize = [8 8];
end

hold off;

% Tight margins before export — TightInset accounts for actual tick label widths,
% ensuring consistent ylabel-to-tick gap regardless of number magnitude.
ax = gca;
ti = ax.TightInset;
ax.LooseInset = ti + [0.02 0.02 0.02 0.02];

% Export
if ~exist(opts.output_dir, 'dir'), mkdir(opts.output_dir); end
pdf_path = fullfile(opts.output_dir, [opts.filename '.pdf']);
exportgraphics(gcf, pdf_path, 'ContentType', 'vector');
close(gcf);

fprintf('  Generated: %s\n', opts.filename);
end
