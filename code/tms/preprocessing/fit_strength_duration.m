%% fit_strength_duration.m - Estimate SDTC and rheobase from RMT across pulse widths
% For every participant x muscle x block, fits the leaky-integrator membrane
% model (Peterchev et al. 2013) to the four RMTs (30, 60, 90, 120 us), using
% the measured cTMS E-field waveforms, to estimate:
%   SDTC     - strength-duration time constant (us)
%   Rheobase - threshold for an infinitely long pulse (% MSO)
% Groups with any missing RMT get NaN.
%
% Input:   results/tms/data/RMT_table.mat              (from fit_io_curves)
%          data/resources/ctms_wvfrm_2025.mat      (measured waveforms)
% Output:  results/tms/data/SDTC_table.mat (+ .csv)     (one row per participant x muscle x block)
%          results/tms/data/SDTC_data.mat               (thresholds + fit per group)
%          results/tms/qc/sd_curves/               (per-participant SD curve plots, optional)

if ~exist('cfg', 'var'), config; end

fprintf('\n=== Fitting strength-duration curves ===\n');

%% Load RMT table
if ~exist('RMT_table', 'var')
    load(fullfile(cfg.dirs.results.tms.data, 'RMT_table.mat'), 'RMT_table');
end
fprintf('RMT_table: %d rows\n', height(RMT_table));

%% Load cTMS waveforms
load(cfg.tms.sdtc.waveform_file, 'ctms_wvfrm');
fs = ctms_wvfrm.fs;                                       % sampling frequency (Hz)
t0 = (1/fs) * 800;                                        % offset to the pulse leading edge
t  = (1:length(ctms_wvfrm.wvfrm(:,1))) .* 1/fs - t0;      % time vector (for plotting)
i_pw = cfg.tms.sdtc.pw_indices;
pw     = ctms_wvfrm.pw(:, i_pw);                          % pulse widths (us)
wvfrms = ctms_wvfrm.wvfrm(:, i_pw);                       % one waveform per column

target_pws = string(reshape(pw, 1, []));
num_pws = numel(target_pws);
fprintf('Using %d pulse widths: %s us\n', num_pws, strjoin(target_pws, ', '));

%% Optimiser settings
opts = struct( ...
    'tau_m0',   cfg.tms.sdtc.tau_m0, ...
    'tau_m_lb', cfg.tms.sdtc.tau_m_lb, ...
    'tau_m_ub', cfg.tms.sdtc.tau_m_ub, ...
    'mt_b0',    cfg.tms.sdtc.mt_b0, ...
    'mt_b_lb',  cfg.tms.sdtc.mt_b_lb, ...
    'mt_b_ub',  cfg.tms.sdtc.mt_b_ub, ...
    'display',  'off');

%% Fit each Subject x Muscle x Block
SDTC_data = struct();
SDTC_table = table('Size', [0, 7], ...
                   'VariableTypes', {'string', 'string', 'string', 'double', 'double', 'double', 'logical'}, ...
                   'VariableNames', {'Subject', 'Muscle', 'Block', 'SDTC', 'Rheobase', 'resnorm', 'FitSuccess'});

groups = unique(RMT_table(:, {'Subject', 'Muscle', 'Block'}), 'rows');
fprintf('Fitting %d subject-muscle-block combinations...\n', height(groups));

for i = 1:height(groups)
    current_subject = groups.Subject{i};
    current_muscle  = groups.Muscle{i};
    current_block   = groups.Block{i};

    subset = RMT_table(strcmp(RMT_table.Subject, current_subject) & ...
                       strcmp(RMT_table.Muscle, current_muscle) & ...
                       strcmp(RMT_table.Block, current_block), :);

    % Thresholds ordered by pulse width
    mt_current = zeros(1, num_pws);
    for j = 1:height(subset)
        pw_idx = find(string(subset.PulseWidth(j)) == target_pws);
        if ~isempty(pw_idx)
            mt_current(pw_idx) = subset.RMT(j);
        end
    end

    if any(mt_current == 0 | isnan(mt_current))
        fprintf('  %s %s %s: missing RMT, recording NaN\n', current_subject, current_muscle, current_block);
        new_row = table({current_subject}, {current_muscle}, {current_block}, NaN, NaN, NaN, false, ...
                        'VariableNames', {'Subject', 'Muscle', 'Block', 'SDTC', 'Rheobase', 'resnorm', 'FitSuccess'});
        SDTC_table = [SDTC_table; new_row]; %#ok<AGROW>
        continue;
    end

    try
        [tau, rb, resnorm] = utils.estTimeConstant(mt_current, fs, wvfrms, opts);
        fit_success = true;
    catch ME
        fprintf('  %s %s %s: fit failed (%s)\n', current_subject, current_muscle, current_block, ME.message);
        tau = NaN; rb = NaN; resnorm = NaN;
        fit_success = false;
    end

    new_row = table({current_subject}, {current_muscle}, {current_block}, tau, rb, resnorm, fit_success, ...
                    'VariableNames', {'Subject', 'Muscle', 'Block', 'SDTC', 'Rheobase', 'resnorm', 'FitSuccess'});
    SDTC_table = [SDTC_table; new_row]; %#ok<AGROW>

    SDTC_data.(current_subject).(current_muscle).(current_block) = struct( ...
        'mt_current', mt_current, 'tau', tau, 'rheobase', rb, ...
        'resnorm', resnorm, 'fit_success', fit_success);
end
fprintf('Fitted %d groups (%d failed or missing)\n', height(SDTC_table), sum(~SDTC_table.FitSuccess));

%% Save
utils.SaveResults(struct('SDTC_data', SDTC_data, 'SDTC_table', SDTC_table), cfg.dirs.results.tms.data);

%% QC plots: one figure of SD curves per participant
if cfg.tms.run_qc_plots
    plots.PlotSDTCCurves(SDTC_table, RMT_table, cfg, fs, wvfrms, pw);
end

fprintf('=== Strength-duration fitting complete ===\n');
