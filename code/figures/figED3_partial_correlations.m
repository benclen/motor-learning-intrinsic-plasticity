%% figED3_partial_correlations.m - Ext. Data Fig. 3 panels: intrinsic vs MEP dissociation
% Exports to results/figures/ (PDF), one file per panel, trained muscle (APB) only:
%   figED3a   SDTC vs learning rate, controlling for MEP change (added-variable plot)
%   figED3b   MEP vs learning rate, controlling for SDTC change
%   figED3c   SDTC change vs MEP change (zero-order)
%   figED3d   rheobase vs learning rate, controlling for MEP change
%   figED3e   MEP vs learning rate, controlling for rheobase change
%   figED3f   rheobase change vs MEP change (zero-order)
% Added-variable plots show the residuals of x and y after linear regression on the
% covariate; the rho and P values are the Spearman partial correlations. Each panel has
% a Theil-Sen line with a 95% bootstrap band (10,000 resamples). N = 34.
% Panels c,f use black points and band with a red line. Titles are added when the figure
% is assembled in Inkscape.
%
% Input:   results/brain_behaviour/data/correlation_data.mat
%          results/brain_behaviour/stats/learning_rate_correlations.mat (partial_mean_results),
%          intrinsic_vs_mep.mat

if ~exist('cfg', 'var'), config; end

fprintf('\n=== Ext. Data Fig. 3: partial correlation panels ===\n');

out_dir = cfg.dirs.figures;
muscle = 'APB';

temp = load(fullfile(cfg.dirs.results.brain_behaviour.data, 'correlation_data.mat'));
mdata = temp.correlation_data(strcmp(temp.correlation_data.Muscle, muscle), :);
temp = load(fullfile(cfg.dirs.results.brain_behaviour.stats, 'learning_rate_correlations.mat'));
partial_mean_results = temp.all_stats.partial_mean_results;
temp = load(fullfile(cfg.dirs.results.brain_behaviour.stats, 'intrinsic_vs_mep.mat'));
intrinsic_mep_results = temp.all_results;

%% Panels a, b, d, e: added-variable plots (learning_rate_correlations section 2a)
% {neuro variable, covariate, result name, ylim, panel}
av_panels = {
    'abs_SDTC',       'abs_MEP_pooled', 'sdtc_vs_slope_mean_ctrl_mep_pooled',     [-3 5], 'figED3a';
    'abs_MEP_pooled', 'abs_SDTC',       'mep_pooled_vs_slope_mean_ctrl_sdtc',     [-3 5], 'figED3b';
    'abs_Rheobase',   'abs_MEP_pooled', 'rheobase_vs_slope_mean_ctrl_mep_pooled', [-4 8], 'figED3d';
    'abs_MEP_pooled', 'abs_Rheobase',   'mep_pooled_vs_slope_mean_ctrl_rheobase', [-4 8], 'figED3e';
};

for p = 1:size(av_panels, 1)
    res = partial_mean_results.(sprintf('%s_%s', muscle, av_panels{p, 3}));

    x = mdata.(av_panels{p, 1});
    y = mdata.slope_mean;
    z = mdata.(av_panels{p, 2});
    valid = ~isnan(x) & ~isnan(y) & ~isnan(z);
    x = x(valid); y = y(valid); z = z(valid);
    n = length(x);

    % Residualize X on Z and Y on Z
    mdl_xz = fitlm(z, x);
    resid_x = mdl_xz.Residuals.Raw;
    mdl_yz = fitlm(z, y);
    resid_y = mdl_yz.Residuals.Raw;

    fig = figure('Visible', 'off', 'Color', 'w');
    fig.Units = 'centimeters';
    fig.Position = [2 2 5.4 5.2];

    ax = gca;
    hold(ax, 'on');
    color = pickNeuroColor(muscle, av_panels{p, 1}, cfg);

    % Theil-Sen fit + bootstrap CI on residuals
    if n > 2
        theilSenBand(ax, resid_x, resid_y, color);
    end

    scatter(ax, resid_x, resid_y, 25, color, 'filled', ...
        'MarkerEdgeColor', 'k', 'MarkerEdgeAlpha', 0.3, 'MarkerFaceAlpha', 0.7);

    xline(ax, 0, '--', 'Color', [0.4 0.4 0.4], 'Alpha', 0.9);
    yline(ax, 0, '--', 'Color', [0.4 0.4 0.4], 'Alpha', 0.9);

    if contains(av_panels{p, 1}, 'SDTC')
        x_label = '\DeltaSDTC (residuals)';
    elseif contains(av_panels{p, 1}, 'Rheobase')
        x_label = '\DeltaRheobase (residuals)';
    else
        x_label = '\DeltaMEP (residuals)';
    end
    xlabel(ax, x_label, 'FontSize', 7, 'FontName', 'Arial');
    ylabel(ax, 'Learning rate (residuals)', 'FontSize', 7, 'FontName', 'Arial');

    ann_str = sprintf('\\rho_{partial} = %.2f, p = %s\np_{FDR} = %s', ...
        res.partial_rho, formatPval(res.partial_p), formatPval(res.partial_p_fdr));
    text(ax, 0.04, 0.98, ann_str, 'Units', 'normalized', ...
        'VerticalAlignment', 'top', 'HorizontalAlignment', 'left', ...
        'FontSize', 7, 'FontName', 'Arial');

    ylim(ax, av_panels{p, 4});

    set(ax, 'FontSize', 6, 'FontName', 'Arial', 'Box', 'off', ...
        'TickDir', 'out', 'LineWidth', 0.5);
    ti = ax.TightInset;
    ax.LooseInset = ti + [0.02 0.02 0.02 0.02];
    hold(ax, 'off');

    savePanel(fig, out_dir, av_panels{p, 5});
end

%% Panels c, f: SDTC / rheobase change vs MEP change (intrinsic_vs_mep section 1)
% {x variable, y variable, x label, y label, result name, panel}
zo_panels = {
    'abs_SDTC',     'abs_MEP_pooled', '\DeltaSDTC (\mus)', '\DeltaMEP (mV)', 'abs_sdtc_vs_mep_pooled',     'figED3c';
    'abs_Rheobase', 'abs_MEP_pooled', '\DeltaRheobase',    '\DeltaMEP (mV)', 'abs_rheobase_vs_mep_pooled', 'figED3f';
};

for p = 1:size(zo_panels, 1)
    res = intrinsic_mep_results.(sprintf('%s_%s', muscle, zo_panels{p, 5}));

    x = mdata.(zo_panels{p, 1});
    y = mdata.(zo_panels{p, 2});
    valid = ~isnan(x) & ~isnan(y);
    x = x(valid); y = y(valid);
    n = length(x);

    fig = figure('Visible', 'off', 'Color', 'w');
    fig.Units = 'centimeters';
    fig.Position = [2 2 5.4 5.2];

    ax = gca;
    hold(ax, 'on');
    color = [0 0 0];                          % black points and band
    line_color = plots.hex2rgb('#F75353');    % red Theil-Sen line

    if n > 2
        theilSenBand(ax, x, y, color, line_color);
    end

    scatter(ax, x, y, 25, color, 'filled', ...
        'MarkerEdgeColor', 'k', 'MarkerEdgeAlpha', 0.7, 'MarkerFaceAlpha', 0.7);

    xline(ax, 0, '--', 'Color', [0.4 0.4 0.4], 'Alpha', 0.9);
    yline(ax, 0, '--', 'Color', [0.4 0.4 0.4], 'Alpha', 0.9);

    xlabel(ax, zo_panels{p, 3}, 'FontSize', 7, 'FontName', 'Arial');
    ylabel(ax, zo_panels{p, 4}, 'FontSize', 7, 'FontName', 'Arial');
    if strcmp(zo_panels{p, 2}, 'abs_MEP_pooled')
        ylim(ax, [-1.5 1.5]);
    end

    ann_str = sprintf('\\rho = %.2f, p = %s\np_{FDR} = %s', ...
        res.spearman_rho, formatPval(res.spearman_p), formatPval(res.spearman_p_fdr));
    text(ax, 0.04, 0.98, ann_str, 'Units', 'normalized', ...
        'VerticalAlignment', 'top', 'HorizontalAlignment', 'left', ...
        'FontSize', 7, 'FontName', 'Arial');

    set(ax, 'FontSize', 6, 'FontName', 'Arial', 'Box', 'off', ...
        'TickDir', 'out', 'LineWidth', 0.5);
    ti = ax.TightInset;
    ax.LooseInset = ti + [0.02 0.02 0.02 0.02];
    hold(ax, 'off');

    savePanel(fig, out_dir, zo_panels{p, 6});
end

fprintf('Ext. Data Fig. 3 panels saved to %s\n', out_dir);


%% ========== LOCAL FUNCTIONS ==========

function theilSenBand(ax, x, y, color, line_color)
%THEILSENBAND Theil-Sen line + 95% bootstrap band of the fitted line (rng(42))
%   The line uses line_color if given, otherwise the band colour.
    if nargin < 5, line_color = color; end
    n = length(x);
    [ts_slope, ts_intercept] = stats.theilSenFit(x, y);
    x_fit = linspace(min(x), max(x), 100)';
    y_fit = ts_intercept + ts_slope * x_fit;

    n_boot = 10000;
    old_rng = rng(42);
    boot_pred = NaN(n_boot, length(x_fit));
    for b = 1:n_boot
        idx_b = randsample(n, n, true);
        [bs, bi] = stats.theilSenFit(x(idx_b), y(idx_b));
        boot_pred(b, :) = bi + bs * x_fit';
    end
    ci_lo = prctile(boot_pred, 2.5, 1)';
    ci_hi = prctile(boot_pred, 97.5, 1)';
    rng(old_rng);

    fill(ax, [x_fit; flipud(x_fit)], [ci_hi; flipud(ci_lo)], ...
        color, 'FaceAlpha', 0.15, 'EdgeColor', 'none');
    plot(ax, x_fit, y_fit, '-', 'Color', line_color, 'LineWidth', 1);
end

function savePanel(fig, out_dir, panel)
    exportgraphics(fig, fullfile(out_dir, [panel '.pdf']), 'ContentType', 'vector', 'Resolution', 300);
    fprintf('  Saved: %s\n', panel);
    close(fig);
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
