%% fig1_methods.m - Fig. 1c panels: cTMS E-field waveforms and an example S-D curve
% Exports to results/figures/ (PDF), one file per panel:
%   fig1c_efield_pw30 ... fig1c_efield_pw120   E-field waveform at each pulse width
%   fig1c_sd_curve                             strength-duration curve, one participant
% The S-D curve shows one representative participant (S21) at baseline (PRE1): measured
% RMT at each pulse width (open circles) and the RMT predicted by that participant's
% fitted SDTC and rheobase (line), for the trained (APB, black) and untrained (ADM, grey)
% muscle. Colours, the SDTC / rheobase labels, the legend and the stacking of the four
% waveforms are done when the figure is assembled in Inkscape.
%
% Input:   data/resources/ctms_wvfrm_2025.mat (cTMS waveforms)
%          results/tms/data/RMT_table.mat, SDTC_data.mat (fit_io_curves, fit_strength_duration)

if ~exist('cfg', 'var'), config; end

fprintf('\n=== Fig. 1c: methods panels ===\n');

out_dir = cfg.dirs.figures;

%% Load waveform data
load(cfg.tms.sdtc.waveform_file, 'ctms_wvfrm');

fs = ctms_wvfrm.fs;
pw_indices = cfg.tms.sdtc.pw_indices;   % waveforms in the file used for 30/60/90/120 us
pw_values  = [30 60 90 120];

%% ========== E-field waveforms (one panel per pulse width) ==========
t0 = (1/fs) * 800;
t_s = (1:size(ctms_wvfrm.wvfrm, 1))' .* (1/fs) - t0;
t_us = t_s * 1e6;

% Figure dimensions
fig_w_cm = 4;
fig_h_cm = 1;

for k = 1:length(pw_indices)
    idx = pw_indices(k);
    wv = ctms_wvfrm.wvfrm(:, idx);

    fig = figure('Visible', 'off', ...
                 'Units', 'centimeters', ...
                 'Position', [0 0 fig_w_cm fig_h_cm], ...
                 'PaperUnits', 'inches', ...
                 'PaperSize', [fig_w_cm fig_h_cm], ...
                 'PaperPosition', [0 0 fig_w_cm fig_h_cm], ...
                 'Color', 'w');

    ax = axes(fig, 'Units', 'normalized');
    plot(ax, t_us, wv, 'k', 'LineWidth', 0.5);

    xlim(ax, [-50 400]);
    ylim(ax, [-0.55 1]);
    xlabel(ax, 'Time (\mus)');
    ylabel(ax, 'E-field (a.u.)');

    set(ax, 'FontName', 'Arial', ...
            'FontSize', 5, ...
            'LineWidth', 0.5, ...
            'Box', 'off', ...
            'TickDir', 'out', ...
            'Color', 'w');

    ti = ax.TightInset;
    ax.Position = [ti(1) ti(2) 1-ti(1)-ti(3) 1-ti(2)-ti(4)];

    fname = fullfile(out_dir, sprintf('fig1c_efield_pw%d.pdf', pw_values(k)));
    exportgraphics(fig, fname, 'ContentType', 'vector', 'BackgroundColor', 'white');
    fprintf('  Saved: %s\n', fname);
    close(fig);
end

%% ========== Strength-duration curve (example participant) ==========
subject = 'S21';                 % representative participant shown in Fig. 1c
muscles = {'APB', 'ADM'};
block   = 'PRE1';
colors  = {[0 0 0], [0.5 0.5 0.5]};

load(fullfile(cfg.dirs.results.tms.data, 'RMT_table.mat'), 'RMT_table');
load(fullfile(cfg.dirs.results.tms.data, 'SDTC_data.mat'), 'SDTC_data');

% Figure setup
fig_w_cm = 4;
fig_h_cm = 2.5;
fig_w_in = fig_w_cm / 2.54;
fig_h_in = fig_h_cm / 2.54;

fig = figure('Visible', 'off', ...
             'Units', 'inches', ...
             'Position', [0 0 fig_w_in fig_h_in], ...
             'PaperUnits', 'inches', ...
             'PaperSize', [fig_w_in fig_h_in], ...
             'PaperPosition', [0 0 fig_w_in fig_h_in], ...
             'Color', 'w');

ax = axes(fig, 'Units', 'normalized');
hold(ax, 'on');

for m = 1:length(muscles)
    muscle = muscles{m};
    col    = colors{m};

    sdtc_info = SDTC_data.(subject).(muscle).(block);
    tau_s = sdtc_info.tau * 1e-6;
    rheobase = sdtc_info.rheobase;

    % First-order membrane filter with the fitted time constant: the predicted RMT is
    % rheobase divided by the peak filtered waveform
    b_filt = 1/(1 + 2*tau_s*fs) .* [1 1];
    a_filt = [1 (1 - 2*tau_s*fs)/(1 + 2*tau_s*fs)];

    rmt_measured  = zeros(1, length(pw_values));
    rmt_predicted = zeros(1, length(pw_values));

    for k = 1:length(pw_values)
        rmt_idx = strcmp(RMT_table.Subject, subject) & ...
                  strcmp(RMT_table.Muscle, muscle) & ...
                  strcmp(RMT_table.Block, block) & ...
                  RMT_table.PulseWidth == pw_values(k);
        rmt_measured(k) = RMT_table.RMT(rmt_idx);

        wv = ctms_wvfrm.wvfrm(:, pw_indices(k));
        rmt_predicted(k) = rheobase / max(filter(b_filt, a_filt, wv));
    end

    % Measured: open circles, no connecting line
    plot(ax, pw_values, rmt_measured, 'o', ...
        'MarkerSize', 4, 'LineWidth', 0.5, ...
        'MarkerEdgeColor', col, 'MarkerFaceColor', 'w');

    % Model fit: line through the predicted RMT at each pulse width
    plot(ax, pw_values, rmt_predicted, '-', ...
        'LineWidth', 0.5, 'MarkerSize', 3, 'Color', col);
end

hold(ax, 'off');

xlabel(ax, 'Pulse width (\mus)', 'FontSize', 5, 'FontName', 'Arial');
ylabel(ax, 'RMT (% MSO)', 'FontSize', 5, 'FontName', 'Arial');

set(ax, 'FontName', 'Arial', ...
        'FontSize', 5, ...
        'LineWidth', 0.5, ...
        'Box', 'off', ...
        'TickDir', 'out', ...
        'Color', 'w', ...
        'XTick', pw_values, ...
        'XLim', [20 130]);

ti = ax.TightInset;
ax.Position = [ti(1) ti(2) 1 - ti(1) - ti(3) 1 - ti(2) - ti(4)];

fname = fullfile(out_dir, 'fig1c_sd_curve.pdf');
exportgraphics(fig, fname, 'ContentType', 'vector', 'BackgroundColor', 'white');
fprintf('  Saved: %s\n', fname);
close(fig);

fprintf('Fig. 1c panels saved to %s\n', out_dir);
