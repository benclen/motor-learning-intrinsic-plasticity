%% fig2_behaviour.m - Fig. 2 panels: learning curve, retention, and their relationships
% Exports to results/figures/ (PDF), one file per panel:
%   fig2a                    group learning curve, baseline + 15 training epochs
%   fig2b_1h                 baseline vs 1 h retention (bars + participants)
%   fig2b_24h_fb             baseline vs 24 h retention with feedback
%   fig2b_24h_nofb           baseline vs 24 h retention without feedback
%   fig2c                    learning rate (mean slope) vs 1 h retention, Pearson + OLS fit
%   fig2d                    24 h (with feedback) vs 1 h retention, Pearson + OLS fit
% Non-learners (cfg.excluded_subjects) are excluded. Titles, legends and significance
% marks are added when the figure is assembled in Inkscape.
%
% Input:   results/behaviour/data/epoched_data.mat, behavioural_change_scores.mat,
%          learning_dynamics.mat
%          results/behaviour/stats/retention_stats.mat (comp_data), behaviour_correlations.mat
%
% The Fig. 2b jitter is seeded (rng(1) before each panel) so the panels are identical
% on every run.

if ~exist('cfg', 'var'), config; end

fprintf('\n=== Fig. 2: behaviour panels ===\n');

out_dir = cfg.dirs.figures;

%% Fig. 2a: group learning curve
load(fullfile(cfg.dirs.results.behaviour.data, 'epoched_data.mat'), 'epoched_data');
epoched_data = epoched_data(~ismember(epoched_data.SubjectID, cfg.excluded_subjects), :);
plotGroupLearningCurve(epoched_data, out_dir, 'fig2a', cfg);

%% Fig. 2b: baseline vs each retention block
% comp_data{c} = [baseline, retention] per participant, for R1, R24-NF, R24+FB
load(fullfile(cfg.dirs.results.behaviour.stats, 'retention_stats.mat'), 'comp_data');

dark_teal = plots.hex2rgb('#0C6156');   % retention (also Fig. 2d)
grey = [0.5, 0.5, 0.5];

% Shared y-limits across all comparisons
all_vals = cell2mat(cellfun(@(x) x(:), comp_data, 'UniformOutput', false));
shared_ymax = max(all_vals) * 1.1;

filenames = {'fig2b_1h', 'fig2b_24h_nofb', 'fig2b_24h_fb'};
xlabels = {'1hr', '24hr_{FB-}', '24hr_{FB+}'};

for c = 1:numel(comp_data)
    rng(1);   % reproducible jitter of the participant points
    % Participant points: baseline darkened grey at 0.6, retention dark teal at 0.5
    plots.bar_scatter(comp_data{c}, [grey; dark_teal], struct( ...
        'ylabel', 'Acceleration (m/s²)', ...
        'xlabel', xlabels{c}, ...
        'filename', filenames{c}, ...
        'output_dir', out_dir, ...
        'fig_width', 1.2, ...
        'fig_height', 6, ...
        'ylim', [0, shared_ymax], ...
        'paired_lines', true, ...
        'scatter_colors', [grey * 0.9; dark_teal], ...
        'scatter_alpha', [0.6, 0.5]));
end

%% Fig. 2c,d: behaviour-behaviour scatter plots
temp = load(fullfile(cfg.dirs.results.behaviour.data, 'behavioural_change_scores.mat'));
scores = temp.behav_change_scores;
scores = scores(~ismember(scores.Subject, cfg.excluded_subjects), :);
temp = load(fullfile(cfg.dirs.results.behaviour.data, 'learning_dynamics.mat'));
ld = temp.learning_dynamics_scores;
scores_ld = outerjoin(scores, ld(:, {'Subject', 'slope_mean'}), ...
    'Keys', 'Subject', 'MergeKeys', true, 'Type', 'left');

load(fullfile(cfg.dirs.results.behaviour.stats, 'behaviour_correlations.mat'), 'behav_corr');

% {x, y, x label, y label, behav_corr field, colour, ylim ([] = auto), panel}
scatter_panels = {
    'abs_R1', 'slope_mean', '1hr (\Delta m/s^2)', '(m/s^2/epoch)', 'slopeMean_vs_r1', [0.400, 0.698, 0.698], [-2 5], 'fig2c';
    'abs_R1', 'abs_R24F',   '1hr (\Delta m/s^2)', '(\Delta m/s^2)', 'r1_vs_r24f',     dark_teal,             [],     'fig2d';
};

for rp = 1:size(scatter_panels, 1)
    x = scores_ld.(scatter_panels{rp, 1});
    y = scores_ld.(scatter_panels{rp, 2});
    valid = ~isnan(x) & ~isnan(y);
    res = behav_corr.(scatter_panels{rp, 5});

    fig = figure('Visible', 'off', 'Color', 'w');
    fig.Units = 'centimeters';
    fig.Position = [2 2 3.5 3];

    plotCorrelationScatter(x(valid), y(valid), scatter_panels{rp, 6}, res, ...
        scatter_panels{rp, 3}, scatter_panels{rp, 4});
    if ~isempty(scatter_panels{rp, 7})
        ylim(scatter_panels{rp, 7});
    end

    set(gca, 'LooseInset', get(gca, 'TightInset'));

    exportgraphics(fig, fullfile(out_dir, [scatter_panels{rp, 8} '.pdf']), 'ContentType', 'vector');
    fprintf('  Saved: %s\n', scatter_panels{rp, 8});
    close(fig);
end

fprintf('Fig. 2 panels saved to %s\n', out_dir);


%% ========== LOCAL FUNCTIONS ==========

function plotGroupLearningCurve(epoched_data, save_dir, filename, cfg)
%PLOTGROUPLEARNINGCURVE Group mean +/- SEM per epoch with individual participants
%   Block names and codes come from cfg.behaviour.

    block_codes = cfg.behaviour.block_codes;
    block_names = cfg.behaviour.block_names;

    % Epoch labels: baseline, then 5 epochs of each practice block (P1-1 ... P3-5)
    all_epoch_labels = {block_codes{1}};
    for i = 2:4
        for j = 1:5
            all_epoch_labels{end+1} = sprintf('%s-%d', block_codes{i}, j); %#ok<AGROW>
        end
    end

    % Display labels: B, 1-15
    display_labels = {'B'};
    for i = 1:15
        display_labels{end+1} = sprintf('%d', i); %#ok<AGROW>
    end

    group_means = [];
    group_sems = [];
    group_x = [];
    group_colors = [];
    group_subj_vals = {};

    % Colours per block
    color_values = {[0.5, 0.5, 0.5];               % Gray (baseline)
                    plots.hex2rgb('#66b2b2');      % Light teal (practice1)
                    plots.hex2rgb('#008080');      % Teal (practice2)
                    plots.hex2rgb('#006666');      % Dark teal (practice3)
                    plots.hex2rgb('#CC99B3');      % (retention1)
                    plots.hex2rgb('#D8B1C5');      % (retention24_nf)
                    plots.hex2rgb('#9C7589')};     % (retention24_f)
    colors = struct();
    for i = 1:length(block_names)
        colors.(block_names{i}) = color_values{i};
    end

    x_pos = 1;
    for i = 1:length(all_epoch_labels)
        epoch_label = all_epoch_labels{i};
        epoch_subset = epoched_data(strcmp(epoched_data.EpochLabel, epoch_label), :);

        if ~isempty(epoch_subset)
            % Between-subject statistics
            subject_means = epoch_subset.Mean_PeakAccel_ms2;
            group_mean = mean(subject_means);
            group_sem = std(subject_means) / sqrt(length(subject_means));

            % Colour by block
            color = [0.5, 0.5, 0.5];
            for k = 1:length(block_codes)
                if strcmp(epoch_label, block_codes{k}) || startsWith(epoch_label, block_codes{k})
                    color = colors.(block_names{k});
                    break;
                end
            end

            group_means(end+1) = group_mean; %#ok<AGROW>
            group_sems(end+1) = group_sem; %#ok<AGROW>
            group_x(end+1) = x_pos; %#ok<AGROW>
            group_colors(end+1,:) = color; %#ok<AGROW>
            group_subj_vals{end+1} = subject_means; %#ok<AGROW>

            % Spacing: 2 per epoch, plus 0.5 after baseline and after P1 / P2
            x_pos = x_pos + 2;
            if strcmp(epoch_label, 'B') || strcmp(epoch_label, 'P1-5') || strcmp(epoch_label, 'P2-5')
                x_pos = x_pos + 0.5;
            end
        end
    end

    fig_width = 6;     % centimeters
    fig_height = 6;

    figure('Units', 'centimeters', 'Position', [0 0 fig_width fig_height], ...
           'Color', 'w', 'Visible', 'off');
    hold on;

    % Individual subject dots (behind mean markers)
    rng(42);  % Reproducible jitter
    for i = 1:length(group_means)
        subj_vals = group_subj_vals{i};
        jitter = (rand(size(subj_vals)) - 0.5) * 0.6;  % +/-0.3 jitter
        scatter(group_x(i) + jitter, subj_vals, 8, group_colors(i,:), 'filled', ...
            'MarkerFaceAlpha', 0.35, 'HandleVisibility', 'off');
    end

    % Error bars
    for i = 1:length(group_means)
        errorbar(group_x(i), group_means(i), group_sems(i), ...
            'LineStyle', 'none', 'Color', group_colors(i,:), 'LineWidth', 1, ...
            'Marker', 'none', 'CapSize', 0, 'HandleVisibility', 'off');
    end

    % Markers (on top of error bars)
    for i = 1:length(group_means)
        plot(group_x(i), group_means(i), 'o', ...
            'MarkerSize', 5, 'MarkerFaceColor', group_colors(i,:), ...
            'Color', group_colors(i,:), 'HandleVisibility', 'off');
    end

    % Formatting
    set(gca, 'FontName', 'Helvetica', 'FontSize', 6, 'LineWidth', 0.5, ...
        'TickDir', 'out', 'Layer', 'top');
    set(gca, 'XTick', group_x, 'XTickLabel', display_labels, 'XTickLabelRotation', 0);
    xlabel('Training epoch (20 trial bins)', 'FontName', 'Helvetica', 'FontSize', 7);
    ylabel('Acceleration (m/s²)', 'FontName', 'Helvetica', 'FontSize', 7);
    ylim([0, inf]);
    xlim([group_x(1) - 1, group_x(end) + 1]);
    box off;
    grid off;
    hold off;

    set(gca, 'LooseInset', get(gca, 'TightInset'));

    exportgraphics(gcf, fullfile(save_dir, [filename '.pdf']), 'ContentType', 'vector');
    close(gcf);
    fprintf('  Saved: %s\n', filename);
end

function plotCorrelationScatter(x, y, color, res, x_label, y_label)
%PLOTCORRELATIONSCATTER Scatter with OLS fit + 95% CI band and Pearson annotation
%   Labels are 7 pt, one point above the figure font size (6).
    n = length(x);
    hold on;

    if n > 2
        mdl = fitlm(x, y);
        x_fit = linspace(min(x), max(x), 100)';
        [y_pred, y_ci] = predict(mdl, x_fit, 'Alpha', 0.05);

        fill([x_fit; flipud(x_fit)], [y_ci(:,2); flipud(y_ci(:,1))], ...
            color, 'FaceAlpha', 0.15, 'EdgeColor', 'none');
        plot(x_fit, y_pred, '-', 'Color', color, 'LineWidth', 1);
    end

    scatter(x, y, 14, color, 'filled', ...
        'MarkerEdgeColor', 'none', 'MarkerFaceAlpha', 0.7);

    xline(0, '--', 'Color', [0.4 0.4 0.4], 'Alpha', 0.9);
    yline(0, '--', 'Color', [0.4 0.4 0.4], 'Alpha', 0.9);

    xlabel(x_label, 'FontSize', 7, 'FontName', 'Arial');
    ylabel(y_label, 'FontSize', 7, 'FontName', 'Arial');

    ann_str = sprintf('r = %.2f\np = %s', res.pearson_r, formatPval(res.pearson_p));

    if res.pearson_r >= 0
        x_ann = 0.04; ha = 'left';
    else
        x_ann = 0.96; ha = 'right';
    end

    text(x_ann, 0.98, ann_str, 'Units', 'normalized', ...
        'VerticalAlignment', 'top', 'HorizontalAlignment', ha, ...
        'FontSize', 6, 'FontName', 'Arial');

    ax = gca;
    set(ax, 'FontSize', 6, 'FontName', 'Arial', 'Box', 'off', ...
        'TickDir', 'out', 'LineWidth', 0.5, 'TickLength', [0.02, 0.02]);
    hold off;
end

function s = formatPval(p)
    if p < 0.001
        s = '< .001';
    else
        s = sprintf('%.3f', p);
    end
end
