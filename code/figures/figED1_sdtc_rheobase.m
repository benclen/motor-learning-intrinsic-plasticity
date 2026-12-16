%% figED1_sdtc_rheobase.m - Ext. Data Fig. 1 panels: SDTC vs rheobase, pre and post
% Exports to results/figures/ (PDF), one file per panel:
%   figED1a   trained muscle (APB)
%   figED1b   untrained muscle (ADM)
% Each panel: pre (open) and post (filled) values per participant, with the fixed-effect
% SDTC-rheobase lines and 95% CIs from the linear mixed-effects model (pre grey dashed,
% post in the muscle colour), and the pre-to-post slope change (delta beta) and its P.
% Legends and titles are added when the figure is assembled in Inkscape.
%
% Input:   results/tms/stats/sdtc_rheobase_lme.mat (sdtcRh, lme_full, lme_tbl)

if ~exist('cfg', 'var'), config; end

fprintf('\n=== Ext. Data Fig. 1: SDTC-rheobase panels ===\n');

out_dir = cfg.dirs.figures;

load(fullfile(cfg.dirs.results.tms.stats, 'sdtc_rheobase_lme.mat'), 'sdtcRh', 'lme_full', 'lme_tbl');
rheo_grand_mean = sdtcRh.rheo_grand_mean;
timepoints = {'BL', 'POST'};
alpha = 0.05;

bl_fit_grey = [0.5 0.5 0.5];
default_text_color = [0.15 0.15 0.15];

% Common axis limits across both muscle panels, spanning all plotted points
% (rheobase to whole %MSO with 1 unit padding; SDTC to the nearest 100 us)
x_lim = [floor(min(lme_tbl.Rheobase)) - 1, ceil(max(lme_tbl.Rheobase)) + 1];
y_lim = [floor(min(lme_tbl.SDTC) / 100) * 100, ceil(max(lme_tbl.SDTC) / 100) * 100];

panels = struct('APB', 'figED1a', 'ADM', 'figED1b');

for m = 1:length(cfg.muscles)
    muscle = cfg.muscles{m};
    if strcmp(muscle, 'APB')
        color = cfg.colors.neuro.SDTC;
    else
        color = cfg.colors.adm;
    end
    muscle_rows = lme_tbl(lme_tbl.Muscle == muscle, :);

    bl_rows = muscle_rows(muscle_rows.Timepoint == 'BL', :);
    post_rows = muscle_rows(muscle_rows.Timepoint == 'POST', :);

    % Prediction grid (Rheobase on x-axis)
    x_fit_raw = linspace(x_lim(1), x_lim(2), 100)';
    x_fit_c = x_fit_raw - rheo_grand_mean;

    fig = figure('Visible', 'off', 'Color', 'w');
    fig.Units = 'centimeters';
    fig.Position = [2 2 4.4 4.2];
    ax = axes(fig);
    hold on;

    % --- Baseline fit + CI (grey dashed, behind) ---
    pred_tbl_bl = table(x_fit_c, ...
        categorical(repmat({'BL'}, 100, 1), timepoints), ...
        categorical(repmat({muscle}, 100, 1), {'ADM', 'APB'}), ...
        repmat(bl_rows.Subject(1), 100, 1), ...
        'VariableNames', {'Rheobase_c', 'Timepoint', 'Muscle', 'Subject'});
    [y_fit_bl, y_ci_bl] = predict(lme_full, pred_tbl_bl, 'Alpha', alpha, 'Conditional', false);

    fill([x_fit_raw; flipud(x_fit_raw)], [y_ci_bl(:,2); flipud(y_ci_bl(:,1))], ...
        bl_fit_grey, 'FaceAlpha', 0.06, 'EdgeColor', 'none');
    plot(x_fit_raw, y_fit_bl, '--', 'Color', bl_fit_grey, 'LineWidth', 1);

    % --- POST fit + CI (muscle colour, solid, on top) ---
    pred_tbl_post = table(x_fit_c, ...
        categorical(repmat({'POST'}, 100, 1), timepoints), ...
        categorical(repmat({muscle}, 100, 1), {'ADM', 'APB'}), ...
        repmat(bl_rows.Subject(1), 100, 1), ...
        'VariableNames', {'Rheobase_c', 'Timepoint', 'Muscle', 'Subject'});
    [y_fit_post, y_ci_post] = predict(lme_full, pred_tbl_post, 'Alpha', alpha, 'Conditional', false);

    fill([x_fit_raw; flipud(x_fit_raw)], [y_ci_post(:,2); flipud(y_ci_post(:,1))], ...
        color, 'FaceAlpha', 0.15, 'EdgeColor', 'none');
    plot(x_fit_raw, y_fit_post, '-', 'Color', color, 'LineWidth', 1.2);

    % --- Data points: BL = open markers, POST = filled ---
    scatter(bl_rows.Rheobase, bl_rows.SDTC, 16, color, ...
        'MarkerEdgeColor', color, 'MarkerEdgeAlpha', 0.5, ...
        'MarkerFaceColor', 'none', 'LineWidth', 0.6);
    scatter(post_rows.Rheobase, post_rows.SDTC, 16, color, 'filled', ...
        'MarkerEdgeColor', 'k', 'MarkerEdgeAlpha', 0.3, 'MarkerFaceAlpha', 0.7);

    xlabel('Rheobase (%MSO)', 'FontSize', 7, 'FontName', 'Arial');
    ylabel('SDTC (\mus)', 'FontSize', 7, 'FontName', 'Arial');

    % --- Annotation: pre-to-post slope change ---
    pm = sdtcRh.per_muscle.(muscle);
    ann_str = sprintf('\\Delta\\beta = %.3f, p = %s', pm.slope_change, formatPval(pm.slope_change_p));
    text(ax, 0.96, 0.98, ann_str, 'Units', 'normalized', ...
        'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', ...
        'FontSize', 7, 'FontName', 'Arial', 'Color', default_text_color);

    xlim(x_lim);
    ylim(y_lim);
    set(ax, 'FontSize', 6, 'FontName', 'Arial', 'Box', 'off', ...
        'TickDir', 'out', 'LineWidth', 0.5, 'TickLength', [0.02 0.025]);

    ti = ax.TightInset;
    ax.LooseInset = ti + [0.02 0.02 0.02 0.02];
    hold off;

    exportgraphics(fig, fullfile(out_dir, [panels.(muscle) '.pdf']), 'ContentType', 'vector');
    fprintf('  Saved: %s\n', panels.(muscle));
    close(fig);
end

fprintf('Ext. Data Fig. 1 panels saved to %s\n', out_dir);


%% ========== LOCAL FUNCTIONS ==========

function s = formatPval(p)
    if p < 0.001
        s = '< .001';
    else
        s = sprintf('%.3f', p);
    end
end
