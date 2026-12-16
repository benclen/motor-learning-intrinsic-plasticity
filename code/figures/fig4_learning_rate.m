%% fig4_learning_rate.m - Fig. 4 panels: neurophysiological change vs learning rate
% Exports to results/figures/ (PDF), one file per panel:
%   fig4a / fig4b / fig4c    trained muscle (APB): SDTC, rheobase, MEP vs mean slope
%   fig4d / fig4e / fig4f    untrained muscle (ADM): the same
% Each panel: participants, Theil-Sen line with a 95% bootstrap band (10,000 resamples),
% and the Spearman rho and FDR-corrected P from learning_rate_correlations. N = 34.
% Titles and legends are added when the figure is assembled in Inkscape.
%
% Input:   results/brain_behaviour/data/correlation_data.mat,
%          results/brain_behaviour/stats/learning_rate_correlations.mat

if ~exist('cfg', 'var'), config; end

fprintf('\n=== Fig. 4: learning rate panels ===\n');

out_dir = cfg.dirs.figures;

temp = load(fullfile(cfg.dirs.results.brain_behaviour.data, 'correlation_data.mat'));
correlation_data = temp.correlation_data;
temp = load(fullfile(cfg.dirs.results.brain_behaviour.stats, 'learning_rate_correlations.mat'));
slope_mean_results = temp.all_stats.slope_mean_results;

% {neuro variable, x label, result name, APB panel, ADM panel}
panels = {
    'abs_SDTC',       '\DeltaSDTC (\mus)',     'sdtc_vs_slope_mean',       'fig4a', 'fig4d';
    'abs_Rheobase',   '\DeltaRheobase (%MSO)', 'rheobase_vs_slope_mean',   'fig4b', 'fig4e';
    'abs_MEP_pooled', '\DeltaMEP (mV)',        'mep_pooled_vs_slope_mean', 'fig4c', 'fig4f';
};
y_label = 'Learning rate (m/s^2 / epoch)';

for p = 1:size(panels, 1)
    for m = 1:length(cfg.muscles)
        muscle = cfg.muscles{m};
        res = slope_mean_results.(sprintf('%s_%s', muscle, panels{p, 3}));
        mdata = correlation_data(strcmp(correlation_data.Muscle, muscle), :);
        x = mdata.(panels{p, 1});
        y = mdata.slope_mean;
        valid = ~isnan(x) & ~isnan(y);

        fig = figure('Visible', 'off', 'Color', 'w');
        fig.Units = 'centimeters';
        fig.Position = [2 2 5.8 5.4];

        plotCorrelationScatter(x(valid), y(valid), pickNeuroColor(muscle, panels{p, 1}, cfg), ...
            res, panels{p, 2}, y_label);

        panel = panels{p, 3 + m};   % APB -> column 4, ADM -> column 5
        exportgraphics(fig, fullfile(out_dir, [panel '.pdf']), 'ContentType', 'vector', 'Resolution', 300);
        fprintf('  Saved: %s\n', panel);
        close(fig);
    end
end

fprintf('Fig. 4 panels saved to %s\n', out_dir);


%% ========== LOCAL FUNCTIONS ==========

function plotCorrelationScatter(x, y, color, res, x_label, y_label)
%PLOTCORRELATIONSCATTER Scatter plot with Theil-Sen fit + bootstrap 95% CI
    n = length(x);
    if n == 0, return; end
    ax = gca;
    hold(ax, 'on');

    % Theil-Sen regression line + bootstrap 95% CI
    if n > 2
        [ts_slope, ts_intercept] = stats.theilSenFit(x, y);
        x_fit = linspace(min(x), max(x), 100)';
        y_pred = ts_intercept + ts_slope * x_fit;

        n_boot = 10000;
        old_rng = rng(42);
        boot_pred = NaN(n_boot, length(x_fit));
        for b = 1:n_boot
            idx = randsample(n, n, true);
            [bs, bi] = stats.theilSenFit(x(idx), y(idx));
            boot_pred(b, :) = bi + bs * x_fit';
        end
        ci_lo = prctile(boot_pred, 2.5, 1)';
        ci_hi = prctile(boot_pred, 97.5, 1)';
        rng(old_rng);

        fill(ax, [x_fit; flipud(x_fit)], [ci_hi; flipud(ci_lo)], ...
            color, 'FaceAlpha', 0.15, 'EdgeColor', 'none');
        plot(ax, x_fit, y_pred, '-', 'Color', color, 'LineWidth', 1);
    end

    % Data points
    scatter(ax, x, y, 15, color, 'filled', ...
        'MarkerEdgeColor', 'k', 'MarkerEdgeAlpha', 0.3, 'MarkerFaceAlpha', 0.7);

    % Reference lines: x = 0 for change scores, y = 0 always
    if contains(x_label, '\Delta')
        xline(ax, 0, '--', 'Color', [0.4 0.4 0.4], 'Alpha', 0.9);
    end
    yline(ax, 0, '--', 'Color', [0.4 0.4 0.4], 'Alpha', 0.9);

    xlabel(ax, x_label, 'FontSize', 7, 'FontName', 'Arial');
    ylabel(ax, y_label, 'FontSize', 7, 'FontName', 'Arial');

    % Fixed axis limits
    if contains(x_label, 'SDTC')
        xlim(ax, [-150 160]);
    elseif contains(x_label, 'Rheobase')
        xlim(ax, [-8 2]);
    elseif contains(x_label, 'MEP')
        xlim(ax, [-1.5 1.5]);
    end
    ylim(ax, [-2 8]);

    ann_str = sprintf('\\rho = %.2f\np_{FDR} = %s', ...
        res.spearman_rho, formatPval(res.spearman_p_fdr));
    text(ax, 0.04, 0.98, ann_str, 'Units', 'normalized', ...
        'VerticalAlignment', 'top', 'HorizontalAlignment', 'left', ...
        'FontSize', 7, 'FontName', 'Arial');

    set(ax, 'FontSize', 6, 'FontName', 'Arial', 'Box', 'off', ...
        'TickDir', 'out', 'LineWidth', 0.5, 'TickLength', [0.02 0.025]);

    ti = ax.TightInset;
    ax.LooseInset = ti + [0.02 0.02 0.02 0.02];
    hold(ax, 'off');
end

function color = pickNeuroColor(muscle, neuro_var, cfg)
%PICKNEUROCOLOR APB by measure, ADM warm grey
    if ~strcmp(muscle, 'APB')
        color = cfg.colors.adm;
        return;
    end
    if contains(neuro_var, 'SDTC')
        color = cfg.colors.neuro.SDTC;
    elseif contains(neuro_var, 'Rheobase')
        color = cfg.colors.neuro.Rheobase;
    else
        color = cfg.colors.neuro.MEP;
    end
end

function s = formatPval(p)
    if p < 0.001
        s = '< .001';
    else
        s = sprintf('%.3f', p);
    end
end
