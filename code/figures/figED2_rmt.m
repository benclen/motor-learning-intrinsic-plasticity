%% figED2_rmt.m - Ext. Data Fig. 2 panels: measured vs model-predicted RMT change
% Exports to results/figures/ (PDF), one file per panel:
%   figED2a   trained muscle (APB)
%   figED2b   untrained muscle (ADM)
% Each panel: measured % change in RMT from baseline (post-averaged, mean +/- SEM) at
% each pulse width, and the change predicted by the forward strength-duration model
% from each participant's pre and post SDTC and rheobase (mean +/- SEM).
% Legends and titles are added when the figure is assembled in Inkscape.
%
% Input:   results/tms/stats/rmt_stats.mat (rmtStats.ForwardModel)

if ~exist('cfg', 'var'), config; end

fprintf('\n=== Ext. Data Fig. 2: RMT forward model panels ===\n');

out_dir = cfg.dirs.figures;

load(fullfile(cfg.dirs.results.tms.stats, 'rmt_stats.mat'), 'rmtStats');
forward = rmtStats.ForwardModel;
pw_vals = forward.pulse_widths;

fig_width = 4.4;
fig_height = 4.2;
pred_color = [0.15 0.15 0.15];

panels = struct('APB', 'figED2a', 'ADM', 'figED2b');

for m = 1:length(cfg.muscles)
    muscle = cfg.muscles{m};
    p = forward.(muscle);
    if strcmp(muscle, 'APB')
        obs_color = cfg.colors.neuro.SDTC;
    else
        obs_color = cfg.colors.adm;
    end

    fig = figure('Units', 'centimeters', 'Position', [2 2 fig_width fig_height], ...
        'Color', 'w', 'Visible', 'off');
    ax = axes(fig);
    hold(ax, 'on');

    yline(ax, 0, '--k', 'LineWidth', 0.5, 'HandleVisibility', 'off');

    % Measured
    errorbar(ax, pw_vals, p.obs_pct, p.obs_sem, ...
        'o-', 'Color', obs_color, 'LineWidth', 1.2, ...
        'MarkerSize', 5, 'MarkerFaceColor', obs_color, 'MarkerEdgeColor', obs_color, ...
        'CapSize', 3);

    % Model prediction
    errorbar(ax, pw_vals, p.pred_pct, p.pred_sem, ...
        'x:', 'Color', pred_color, 'LineWidth', 0.75, ...
        'MarkerSize', 4, 'MarkerEdgeColor', pred_color, ...
        'CapSize', 2);

    set(ax, 'FontName', 'Arial', 'FontSize', 6, 'LineWidth', 0.5, ...
        'TickDir', 'out', 'TickLength', [0.02 0.025], 'Layer', 'top');
    set(ax, 'XTick', pw_vals);
    xlim(ax, [20 130]);
    ylim(ax, [-2 2.5]);         % top at 2.5 so the APB model error bar at 30 us isn't clipped
    set(ax, 'YTick', -2:1:2);
    xlabel(ax, 'pulse width (\mus)', 'FontName', 'Arial', 'FontSize', 7);
    ylabel(ax, '\DeltaRMT (%)', 'FontName', 'Arial', 'FontSize', 7);
    box(ax, 'off');

    ti = ax.TightInset;
    ax.LooseInset = ti + [0.02 0.02 0.02 0.02];
    hold(ax, 'off');

    exportgraphics(fig, fullfile(out_dir, [panels.(muscle) '.pdf']), 'ContentType', 'vector');
    fprintf('  Saved: %s\n', panels.(muscle));
    close(fig);
end

fprintf('Ext. Data Fig. 2 panels saved to %s\n', out_dir);
