%% fig3_neurophysiology.m - Fig. 3 panels: SDTC, rheobase and MEP amplitude, pre vs post
% Exports to results/figures/ (PDF), one file per panel:
%   fig3a_trained / fig3a_untrained   SDTC, pre vs collapsed post (bars + participants)
%   fig3b                             SDTC time course (pre, 5, 30, 60 min)
%   fig3c_trained / fig3c_untrained   rheobase, pre vs post
%   fig3d                             rheobase time course
%   fig3e_trained / fig3e_untrained   MEP amplitude (pulse-width-averaged), pre vs post
%   fig3f                             MEP time course
% All values are normalised to the group-mean baseline per muscle. Titles, legends and
% significance marks are added when the figure is assembled in Inkscape.
%
% Input:   results/tms/data/sdtc_analysis.mat (SDTC_norm, SDTC_collapsed)
%          results/tms/data/mep_subject_tables.mat (MEP_pooled, MEP_pooled_coll)
%
% Bars and time courses are drawn with plots.barScatter and plots.timecourse. The
% bar-panel jitter is seeded (rng(1) before each panel) so the panels are identical on
% every run.

if ~exist('cfg', 'var'), config; end

fprintf('\n=== Fig. 3: neurophysiology panels ===\n');

out_dir = cfg.dirs.figures;

load(fullfile(cfg.dirs.results.tms.data, 'sdtc_analysis.mat'), 'SDTC_norm', 'SDTC_collapsed');
load(fullfile(cfg.dirs.results.tms.data, 'mep_subject_tables.mat'), 'MEP_pooled', 'MEP_pooled_coll');

% Panel letters for the pre vs post bars and the time course of each measure:
% {table column, colour key, bar panel, time-course panel, bar ylim, time-course ylim,
%  time-course y label}
measures = {
    'norm_SDTC',     'SDTC',     'fig3a', 'fig3b', [0.5 2.5], [0.95 1.2],  'SDTC (norm.)';
    'norm_Rheobase', 'Rheobase', 'fig3c', 'fig3d', [0.4 2],   [0.85 1.05], 'Rheobase (norm.)';
    'norm_MEPamp',   'MEP',      'fig3e', 'fig3f', [0 4],     [0.7 1.5],   'MEP Amplitude (norm.)';
};

for i = 1:size(measures, 1)
    measure_col = measures{i, 1};
    colour_key  = measures{i, 2};

    if strcmp(colour_key, 'MEP')
        collapsed = MEP_pooled_coll;
        blocks_tbl = MEP_pooled;
    else
        collapsed = SDTC_collapsed;
        blocks_tbl = SDTC_norm;
    end

    %% Pre vs post bars
    % 4-column matrix: APB_BASELINE, APB_POST, ADM_BASELINE, ADM_POST
    subjects = unique(collapsed.Subject);
    collapsed_matrix = NaN(length(subjects), 4);
    muscle_order = {'APB', 'APB', 'ADM', 'ADM'};
    block_order  = {'BASELINE', 'POST', 'BASELINE', 'POST'};
    for s = 1:length(subjects)
        for col_idx = 1:4
            idx = strcmp(collapsed.Subject, subjects{s}) & ...
                  strcmp(collapsed.Muscle, muscle_order{col_idx}) & ...
                  strcmp(collapsed.Block, block_order{col_idx});
            if any(idx)
                collapsed_matrix(s, col_idx) = collapsed.(measure_col)(idx);
            end
        end
    end

    for m = {'APB', 'ADM'}
        muscle = m{1};
        if strcmp(muscle, 'APB')
            cols = [1 2];
            mcol = cfg.colors.neuro.(colour_key);
            panel = [measures{i, 3} '_trained'];
        else
            cols = [3 4];
            mcol = cfg.colors.adm;
            panel = [measures{i, 3} '_untrained'];
        end

        bar_opts = struct();
        bar_opts.ylabel = '';
        bar_opts.filename = panel;
        bar_opts.output_dir = out_dir;
        bar_opts.fig_width = 1;
        bar_opts.fig_height = 5.5;
        bar_opts.paired_lines = true;
        bar_opts.reference_line = 1.0;
        bar_opts.bar_alpha = [0.2 1];
        bar_opts.ylim = measures{i, 5};

        rng(1);   % reproducible jitter of the participant points
        plots.barScatter(collapsed_matrix(:, cols), {'Pre', 'Post'}, [mcol; mcol], bar_opts);
    end

    %% Time course (pre, 5, 30, 60 min), mean +/- SEM per muscle
    tc_opts = struct();
    tc_opts.ylabel = measures{i, 7};
    tc_opts.filename = measures{i, 4};
    tc_opts.output_dir = out_dir;
    tc_opts.reference_line = 1.0;
    tc_opts.jitter = 0.06;
    tc_opts.ylim = measures{i, 6};
    tc_opts.fig_width = 5.25;
    tc_opts.fig_height = 5;
    tc_opts.colors = struct('APB', cfg.colors.neuro.(colour_key), 'ADM', cfg.colors.adm);

    plots.timecourse(blocks_tbl, struct(), measure_col, tc_opts);
end

fprintf('Fig. 3 panels saved to %s\n', out_dir);
