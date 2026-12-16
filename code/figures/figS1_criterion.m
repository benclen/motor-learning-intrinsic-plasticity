%% figS1_criterion.m - Supplementary Fig. S1 panels: SDTC / rheobase change by MEP criterion
% Exports to results/figures/ (PDF), one file per panel:
%   figS1a   normalised pre-to-post SDTC change at each response criterion
%   figS1b   normalised pre-to-post rheobase change at each response criterion
% Bars are mean +/- SEM per criterion (50, 100, 200, 300 uV) for the trained (APB, left)
% and untrained (ADM, right) muscles. Legends and titles are added in Inkscape.
%
% Input:   results/tms/stats/criterion_sensitivity.mat (criterionStats.ChangeDescriptives)

if ~exist('cfg', 'var'), config; end

fprintf('\n=== Supp. Fig. S1: criterion sensitivity panels ===\n');

load(fullfile(cfg.dirs.results.tms.stats, 'criterion_sensitivity.mat'), 'criterionStats');
changeStats = criterionStats.ChangeDescriptives;

% Dimensions match the Ext. Data Fig. 2 panels
bar_opts = struct('output_dir', cfg.dirs.figures, 'fig_width', 4.4, 'fig_height', 4.2);

o = bar_opts;
o.measure = 'SDTC_norm'; o.colour_key = 'SDTC';
o.ylabel = '\DeltaSDTC (norm.)'; o.filename = 'figS1a';
plotCriterionBars(changeStats, cfg, o);

o = bar_opts;
o.measure = 'Rheo_norm'; o.colour_key = 'Rheobase';
o.ylabel = '\DeltaRheobase (norm.)'; o.filename = 'figS1b';
plotCriterionBars(changeStats, cfg, o);

fprintf('Supp. Fig. S1 panels saved to %s\n', cfg.dirs.figures);


%% ========== LOCAL FUNCTIONS ==========

function plotCriterionBars(statsTable, cfg, opts)
%PLOTCRITERIONBARS Grouped bar panel: one measure, criterion on x, APB vs ADM bars.
%   opts: measure, colour_key ('SDTC' / 'Rheobase'), ylabel, filename, output_dir,
%         fig_width, fig_height (cm)

    % APB takes the measure's neuro colour; ADM is the warm grey used throughout.
    muscles = {'APB', 'ADM'};
    bar_colors = struct('APB', cfg.colors.neuro.(opts.colour_key), ...
                        'ADM', cfg.colors.adm);

    % Bar geometry: criterion groups at 1:n, two dodged bars per group
    bar_w  = 0.34;
    offset = struct('APB', -0.19, 'ADM', +0.19);
    err_color = [0.15 0.15 0.15];

    fig = figure('Units', 'centimeters', 'Position', [2 2 opts.fig_width opts.fig_height], ...
        'Color', 'w', 'Visible', 'off');
    ax = axes(fig);
    hold(ax, 'on');

    yline(ax, 0, '--k', 'LineWidth', 0.5, 'HandleVisibility', 'off');

    crit_uv = [];
    for mi = 1:numel(muscles)
        muscle = muscles{mi};
        sub_stats = statsTable(strcmp(statsTable.Measure, opts.measure) & ...
                               strcmp(statsTable.Muscle, muscle), :);
        sub_stats = sortrows(sub_stats, 'CriterionUV');
        crit_uv = sub_stats.CriterionUV;

        x = (1:height(sub_stats))' + offset.(muscle);
        y = sub_stats.Mean;

        bar(ax, x, y, bar_w, 'FaceColor', bar_colors.(muscle), 'EdgeColor', 'none', ...
            'DisplayName', muscle);
        errorbar(ax, x, y, sub_stats.SE, 'LineStyle', 'none', 'Color', err_color, ...
            'LineWidth', 0.5, 'CapSize', 2, 'HandleVisibility', 'off');
    end

    set(ax, 'FontName', 'Arial', 'FontSize', 6, 'LineWidth', 0.5, ...
        'TickDir', 'out', 'TickLength', [0.02 0.025], 'Layer', 'top');
    set(ax, 'XTick', 1:numel(crit_uv), 'XTickLabel', compose('%d', crit_uv));
    xlim(ax, [0.5, numel(crit_uv) + 0.5]);
    xlabel(ax, 'response criterion (\muV)', 'FontName', 'Arial', 'FontSize', 7);
    ylabel(ax, opts.ylabel, 'FontName', 'Arial', 'FontSize', 7);
    box(ax, 'off');

    ti = ax.TightInset;
    ax.LooseInset = ti + [0.02 0.02 0.02 0.02];
    hold(ax, 'off');

    exportgraphics(fig, fullfile(opts.output_dir, [opts.filename '.pdf']), 'ContentType', 'vector');
    close(fig);
    fprintf('  Saved: %s\n', opts.filename);
end
