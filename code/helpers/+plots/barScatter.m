function barScatter(data_matrix, categories, colors, opts)
%% BARSCATTER Bar + jittered scatter + mean±SEM plot
%
% INPUTS:
%   data_matrix  - [n_subjects × n_categories] numeric matrix (NaN-tolerant)
%   categories   - Cell array of x-tick labels
%   colors       - [n_categories × 3] RGB matrix (bar fill colours)
%   opts         - Struct with fields:
%       .ylabel         - Y-axis label
%       .filename       - Output filename (without extension)
%       .output_dir     - Directory to save figure
%       .reference_line - (Optional) value for horizontal dashed reference line
%       .fig_width      - (Optional) figure width in cm (default: 7)
%       .fig_height     - (Optional) figure height in cm (default: 7)
%       .paired_lines   - (Optional) logical, draw paired connecting lines
%       .bar_alpha      - (Optional) bar face alpha, scalar or [1 x n_cats] per-category vector (default: 0.3)
%       .scatter_alpha  - (Optional) scatter marker alpha (default: 0.6)
%       .scatter_size   - (Optional) scatter marker size (default: 16)
%       .scatter_edge_color - (Optional) scatter marker edge colour (default: [0.45 0.45 0.45], mid-grey)
%       .scatter_edge_width - (Optional) scatter marker edge line width (default: 0.5)
%       .bar_edge_color - (Optional) bar edge colour (default: [0 0 0])
%       .bar_edge_width - (Optional) bar edge line width (default: 1.0)
%       .bar_edge_alpha - (Optional) bar edge alpha (default: 0.6)
%       .ylim           - (Optional) [ymin ymax] to override auto y-limits

arguments
    data_matrix (:,:) double
    categories cell
    colors (:,3) double
    opts struct
end

fig_width = 7;
fig_height = 7;
if isfield(opts, 'fig_width'), fig_width = opts.fig_width; end
if isfield(opts, 'fig_height'), fig_height = opts.fig_height; end

bar_alpha = 0.4;
scatter_alpha = 1;
scatter_size = 6;
scatter_edge_color = [0.45 0.45 0.45];
scatter_edge_width = 0.5;
bar_edge_color = [0.15 0.15 0.15];
bar_edge_width = 0.8;
bar_edge_alpha = 0.8;
if isfield(opts, 'bar_alpha'), bar_alpha = opts.bar_alpha; end
if isfield(opts, 'scatter_alpha'), scatter_alpha = opts.scatter_alpha; end
if isfield(opts, 'scatter_size'), scatter_size = opts.scatter_size; end
if isfield(opts, 'scatter_edge_color'), scatter_edge_color = opts.scatter_edge_color; end
if isfield(opts, 'scatter_edge_width'), scatter_edge_width = opts.scatter_edge_width; end
if isfield(opts, 'bar_edge_color'), bar_edge_color = opts.bar_edge_color; end
if isfield(opts, 'bar_edge_width'), bar_edge_width = opts.bar_edge_width; end
if isfield(opts, 'bar_edge_alpha'), bar_edge_alpha = opts.bar_edge_alpha; end

n_subj = size(data_matrix, 1);
n_cats = size(data_matrix, 2);

% Broadcast scalar bar_alpha to per-category vector
if isscalar(bar_alpha)
    bar_alpha = repmat(bar_alpha, 1, n_cats);
end

x_pos = 1:n_cats;
bar_hw = 0.5;  % bars touch at integer spacing

% Precompute jitter
jitter_base = (rand(n_subj, n_cats) - 0.5) * 0.15;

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

% Precompute per-bar stats (reused across the draw passes below)
valid_idx_cell = cell(1, n_cats);
col_data_clean_cell = cell(1, n_cats);
mean_vals = NaN(1, n_cats);
sem_vals = NaN(1, n_cats);
for c = 1:n_cats
    col_data = data_matrix(:, c);
    valid_idx = ~isnan(col_data);
    col_data_clean = col_data(valid_idx);
    valid_idx_cell{c} = valid_idx;
    col_data_clean_cell{c} = col_data_clean;
    if ~isempty(col_data_clean)
        mean_vals(c) = mean(col_data_clean);
        sem_vals(c) = std(col_data_clean) / sqrt(length(col_data_clean));
    end
end

% Pass 1: bars
for c = 1:n_cats
    xc = x_pos(c);
    m = mean_vals(c);
    if isnan(m), continue; end

    % Bar fill (no edge — bottom merges with axis)
    x_rect = [xc - bar_hw, xc + bar_hw, xc + bar_hw, xc - bar_hw];
    y_rect = [0, 0, m, m];
    fill(x_rect, y_rect, colors(c,:), ...
        'FaceAlpha', bar_alpha(c), 'EdgeColor', 'none', ...
        'HandleVisibility', 'off');
    % Bar edge — left, top, right only (3-sided)
    edge_rgba = [bar_edge_color, bar_edge_alpha];
    plot([xc - bar_hw, xc - bar_hw, xc + bar_hw, xc + bar_hw], ...
         [0, m, m, 0], ...
         'Color', edge_rgba, 'LineWidth', bar_edge_width, ...
         'HandleVisibility', 'off');
end

% Pass 2: paired connecting lines
if isfield(opts, 'paired_lines') && opts.paired_lines && n_cats >= 2
    for s = 1:n_subj
        vals = data_matrix(s, :);
        if any(isnan(vals)), continue; end
        x_line = x_pos + jitter_base(s, :);
        plot(x_line, vals, '-', 'Color', [0.5 0.5 0.5 0.25], ...
            'LineWidth', 0.5, 'HandleVisibility', 'off');
    end
end

% Pass 3: scatter (white fill, thin mid-grey edge)
for c = 1:n_cats
    valid_idx = valid_idx_cell{c};
    col_data_clean = col_data_clean_cell{c};
    if isempty(col_data_clean), continue; end
    xc = x_pos(c);
    scatter(xc + jitter_base(valid_idx, c), col_data_clean, ...
        scatter_size, 'MarkerFaceColor', [1 1 1], 'MarkerEdgeColor', scatter_edge_color, ...
        'LineWidth', scatter_edge_width, 'MarkerFaceAlpha', scatter_alpha, ...
        'HandleVisibility', 'off');
end

% Pass 4: SEM errorbars
for c = 1:n_cats
    xc = x_pos(c);
    m = mean_vals(c);
    sem = sem_vals(c);
    if isnan(m), continue; end
    errorbar(xc, m, sem, 'Color', [0.15, 0.15, 0.15], 'LineWidth', 1.5, 'CapSize', 0, ...
        'LineStyle', 'none', 'HandleVisibility', 'off');
end

% Formatting
set(ax, 'FontName', 'Arial', 'FontSize', 6, 'LineWidth', 0.5, 'TickDir', 'out');
xlim([x_pos(1) - 0.85, x_pos(end) + 0.85]);
ylim(yl);
xticks(x_pos);
xticklabels(categories);
ylabel(opts.ylabel, 'FontName', 'Arial', 'FontSize', 6);
box off;
hold off;

% Tighten whitespace
ax.LooseInset = ax.TightInset;

% Export
if ~exist(opts.output_dir, 'dir'), mkdir(opts.output_dir); end
pdf_path = fullfile(opts.output_dir, [opts.filename '.pdf']);
exportgraphics(fig, pdf_path, 'ContentType', 'vector');
close(fig);

fprintf('  Generated: %s\n', opts.filename);
end
