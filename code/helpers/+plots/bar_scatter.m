function bar_scatter(data_matrix, colors, opts)
%% BAR_SCATTER Bar + jittered scatter + mean±SEM plot
%
% INPUTS:
%   data_matrix  - [n_subjects × n_categories] numeric matrix (NaN-tolerant)
%   colors       - [n_categories × 3] RGB matrix (bar fill colours)
%   opts         - Struct with fields:
%       .ylabel         - Y-axis label
%       .xlabel         - X-axis label (single centered label)
%       .filename       - Output filename (without extension)
%       .output_dir     - Directory to save figure
%       .reference_line - (Optional) value for horizontal dashed reference line
%       .fig_width      - (Optional) figure width in cm (default: 7)
%       .fig_height     - (Optional) figure height in cm (default: 7)
%       .paired_lines   - (Optional) logical, draw paired connecting lines
%       .bar_alpha      - (Optional) bar face alpha (default: 0.4)
%       .scatter_alpha  - (Optional) scatter marker alpha, scalar or [1 x n_cats] per-category vector (default: 0.6)
%       .scatter_colors - (Optional) [n_cats x 3] scatter marker colours (default: colors darkened by 0.9)
%       .scatter_size   - (Optional) scatter marker size (default: 12)
%       .bar_edge_color - (Optional) bar edge colour (default: [0 0 0])
%       .bar_edge_width - (Optional) bar edge line width (default: 0.7)
%       .bar_edge_alpha - (Optional) bar edge alpha (default: 0.6)
%       .ylim           - (Optional) [ymin ymax] to override auto y-limits

arguments
    data_matrix (:,:) double
    colors (:,3) double
    opts struct
end

fig_width = 7;
fig_height = 7;
if isfield(opts, 'fig_width'), fig_width = opts.fig_width; end
if isfield(opts, 'fig_height'), fig_height = opts.fig_height; end

bar_alpha = 0.4;
scatter_alpha = 0.6;
scatter_size = 12;
bar_edge_color = [0 0 0];
bar_edge_width = 0.7;
bar_edge_alpha = 0.6;
scatter_darken = 0.9;
if isfield(opts, 'bar_alpha'), bar_alpha = opts.bar_alpha; end
if isfield(opts, 'scatter_alpha'), scatter_alpha = opts.scatter_alpha; end
if isfield(opts, 'scatter_size'), scatter_size = opts.scatter_size; end
if isfield(opts, 'bar_edge_color'), bar_edge_color = opts.bar_edge_color; end
if isfield(opts, 'bar_edge_width'), bar_edge_width = opts.bar_edge_width; end
if isfield(opts, 'bar_edge_alpha'), bar_edge_alpha = opts.bar_edge_alpha; end
if isfield(opts, 'scatter_darken'), scatter_darken = opts.scatter_darken; end

n_subj = size(data_matrix, 1);
n_cats = size(data_matrix, 2);
x_pos = 1:n_cats;
bar_hw = 0.5;

% Precompute jitter
jitter_base = (rand(n_subj, n_cats) - 0.5) * 0.2;

% Y-limits
if isfield(opts, 'ylim') && ~isempty(opts.ylim)
    yl = opts.ylim;
else
    valid = data_matrix(~isnan(data_matrix));
    yl = [0, max(valid) * 1.1];
end

fig = figure('Units', 'centimeters', 'Position', [0 0 fig_width fig_height], ...
    'Color', 'w', 'Visible', 'off');
ax = axes(fig);
hold on;

% Reference line
if isfield(opts, 'reference_line') && ~isempty(opts.reference_line)
    yline(opts.reference_line, 'k--', 'LineWidth', 0.5);
end

% Paired connecting lines
if isfield(opts, 'paired_lines') && opts.paired_lines && n_cats >= 2
    for s = 1:n_subj
        vals = data_matrix(s, :);
        if any(isnan(vals)), continue; end
        x_line = x_pos + jitter_base(s, :);
        plot(x_line, vals, '-', 'Color', [0.7 0.7 0.7 0.4], ...
            'LineWidth', 0.5, 'HandleVisibility', 'off');
    end
end

% Bars, scatter, error bars
for b = 1:n_cats
    col_data = data_matrix(:, b);
    valid_idx = ~isnan(col_data);
    col_data_clean = col_data(valid_idx);
    xc = x_pos(b);

    if ~isempty(col_data_clean)
        m = mean(col_data_clean);

        % Bar fill
        x_rect = [xc - bar_hw, xc + bar_hw, xc + bar_hw, xc - bar_hw];
        y_rect = [0, 0, m, m];
        fill(x_rect, y_rect, colors(b,:), ...
            'FaceAlpha', bar_alpha, 'EdgeColor', 'none', ...
            'HandleVisibility', 'off');
        % Bar edge — 3-sided (left, top, right)
        edge_rgba = [bar_edge_color, bar_edge_alpha];
        plot([xc - bar_hw, xc - bar_hw, xc + bar_hw, xc + bar_hw], ...
             [0, m, m, 0], ...
             'Color', edge_rgba, 'LineWidth', bar_edge_width, ...
             'HandleVisibility', 'off');

        % Scatter
        dot_color = colors(b,:) * scatter_darken;
        if isfield(opts, 'scatter_colors'), dot_color = opts.scatter_colors(b,:); end
        dot_alpha = scatter_alpha(min(b, numel(scatter_alpha)));
        scatter(xc + jitter_base(valid_idx, b), col_data_clean, ...
            scatter_size, dot_color, 'filled', ...
            'MarkerFaceAlpha', dot_alpha, 'HandleVisibility', 'off');

        % SEM errorbar
        sem = std(col_data_clean) / sqrt(length(col_data_clean));
        errorbar(xc, m, sem, 'k', 'LineWidth', 1, 'CapSize', 0, ...
            'LineStyle', 'none', 'HandleVisibility', 'off');
    end
end

% Formatting
set(ax, 'FontName', 'Arial', 'FontSize', 6, 'LineWidth', 0.5, ...
    'TickDir', 'out', 'Layer', 'top');
xlim([x_pos(1) - 0.85, x_pos(end) + 0.85]);
ylim(yl);

% X-tick: single centered label or per-bar
if isfield(opts, 'xlabel') && ~isempty(opts.xlabel)
    xticks(mean(x_pos));
    xticklabels({opts.xlabel});
else
    xticks(x_pos);
end

xlabel('Epoch', 'FontName', 'Arial', 'FontSize', 7);
ylabel(opts.ylabel, 'FontName', 'Arial', 'FontSize', 7);
box off;
hold off;

% Tighten whitespace
set(ax, 'LooseInset', get(ax, 'TightInset'));

% Export
if ~exist(opts.output_dir, 'dir'), mkdir(opts.output_dir); end
pdf_path = fullfile(opts.output_dir, [opts.filename '.pdf']);
exportgraphics(fig, pdf_path, 'ContentType', 'vector');
close(fig);

fprintf('  Generated: %s\n', opts.filename);
end
