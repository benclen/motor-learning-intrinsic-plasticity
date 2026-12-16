%% config.m - Project configuration: paths, participants and analysis parameters
% Run this before any pipeline script (run_all.m does it once at the start).
% It leaves a single struct, `cfg`, in the workspace:
%
%   cfg.dirs        folder paths (all absolute, so scripts work from any directory)
%   cfg.subjects    participant IDs (from data/participants.csv)
%   cfg.excluded_subjects   non-learners (from results/behaviour/data/non_learners.csv)
%   cfg.muscles     shared design constants
%   cfg.colors      shared plotting colours
%   cfg.tms         TMS-EMG parameters        (MEP extraction, IO and SD fitting)
%   cfg.behaviour   behavioural task parameters (peak detection, epoching)
%   cfg.bb          brain-behaviour parameters

fprintf('\n=== Initialising configuration ===\n');

cfg = struct();

%% Paths
cfg.dirs.root      = fileparts(fileparts(mfilename('fullpath')));   % code/ -> project root
cfg.dirs.code      = fullfile(cfg.dirs.root, 'code');
cfg.dirs.data      = fullfile(cfg.dirs.root, 'data');               % data/S*/tms, data/S*/behaviour
cfg.dirs.resources = fullfile(cfg.dirs.data, 'resources');
cfg.dirs.figures   = fullfile(cfg.dirs.root, 'results', 'figures');  % paper figure panels

% Derived outputs, one folder per part of the pipeline, each split into
%   data/   intermediate tables (per trial or participant) that later stages read
%   stats/  statistical results
%   qc/     quality-control figures (per-subject IO curves, SD fits, trial plots); not in the paper
cfg.dirs.results.tms.data              = fullfile(cfg.dirs.root, 'results', 'tms', 'data');
cfg.dirs.results.tms.stats             = fullfile(cfg.dirs.root, 'results', 'tms', 'stats');
cfg.dirs.results.behaviour.data        = fullfile(cfg.dirs.root, 'results', 'behaviour', 'data');
cfg.dirs.results.behaviour.stats       = fullfile(cfg.dirs.root, 'results', 'behaviour', 'stats');
cfg.dirs.results.brain_behaviour.data  = fullfile(cfg.dirs.root, 'results', 'brain_behaviour', 'data');
cfg.dirs.results.brain_behaviour.stats = fullfile(cfg.dirs.root, 'results', 'brain_behaviour', 'stats');
cfg.dirs.results.tables                = fullfile(cfg.dirs.root, 'results', 'tables');  % SI tables as CSV
cfg.dirs.qc.tms       = fullfile(cfg.dirs.root, 'results', 'tms', 'qc');
cfg.dirs.qc.behaviour = fullfile(cfg.dirs.root, 'results', 'behaviour', 'qc');

% Create output folders if they don't exist yet
out_dirs = {cfg.dirs.results.tms.data, cfg.dirs.results.tms.stats, ...
            cfg.dirs.results.behaviour.data, cfg.dirs.results.behaviour.stats, ...
            cfg.dirs.results.brain_behaviour.data, cfg.dirs.results.brain_behaviour.stats, ...
            cfg.dirs.results.tables, cfg.dirs.qc.tms, cfg.dirs.qc.behaviour, cfg.dirs.figures};
for i = 1:numel(out_dirs)
    if ~exist(out_dirs{i}, 'dir'), mkdir(out_dirs{i}); end
end

% Put all code (pipeline scripts, figure scripts in code/figures/, helpers) on the MATLAB path.
% genpath skips +package folders; their functions are called as plots.x, stats.x, utils.x
% Because everything shares one path, script names must be unique across folders.
addpath(genpath(cfg.dirs.code));

%% Participants
% data/participants.csv is the single source for who is in the study.
% Columns: participant_id, sex, age, handedness, has_tms, has_behaviour, has_24h
cfg.participants = readtable(fullfile(cfg.dirs.data, 'participants.csv'), ...
    'TextType', 'char', 'TreatAsMissing', 'n/a', 'Delimiter', ',');

% Sorted alphabetically (S1, S10, S11, ..., S9). Subject order affects bootstrap
% resampling, so keep it.
cfg.subjects = sort(cfg.participants.participant_id)';

% Non-learners: mean peak acceleration did not exceed baseline in any practice block
% (P1-P3) or at 1-h retention. Excluded from all group analyses (N = 35 neurophysiology;
% N = 34 behaviour and brain-behaviour, as S13 has no behavioural data). They are
% identified from the data by compute_change_scores, which writes non_learners.csv;
% every later stage reads the list from here. Before that file exists (a fresh
% project), nobody is excluded and a warning says so.
nl_file = fullfile(cfg.dirs.results.behaviour.data, 'non_learners.csv');
if isfile(nl_file)
    nl = readtable(nl_file, 'TextType', 'char', 'Delimiter', ',');
    cfg.excluded_subjects = sort(nl.participant_id)';
else
    cfg.excluded_subjects = {};
    warning('config:noNonLearners', ['%s not found, so no participants are excluded. ' ...
        'Run the behaviour preprocessing (compute_change_scores) first.'], nl_file);
end

%% Design constants (shared)
cfg.muscles = {'APB', 'ADM'};   % APB = trained, ADM = untrained control

%% Colours (shared)
cfg.colors.neuro = struct( ...
    'SDTC',     [0.3216 0.7725 0.6588], ... % #52C5A8
    'Rheobase', [0.878  0.314  0.620], ...  % #E0509E
    'MEP',      [0.322  0.573  0.773]);     % #5292C5
cfg.colors.adm = [0.702 0.690 0.659];       % #B3B0A8 warm grey
cfg.colors.pulse_width = struct( ...
    'pw_30',  plots.hex2rgb('#A3D5D3'), ... % pale aqua
    'pw_60',  plots.hex2rgb('#7ABEA8'), ... % mint green
    'pw_90',  plots.hex2rgb('#4D8C76'), ... % muted teal
    'pw_120', plots.hex2rgb('#2E4A7D'));    % dark blue

%% TMS-EMG parameters
cfg.tms.pulse_widths = {'30', '60', '90', '120'};                  % microseconds
cfg.tms.blocks       = {'PRE1', 'PRE2', 'POST1', 'POST2', 'POST3'}; % measurement blocks
cfg.tms.baseline_blocks = {'PRE1', 'PRE2'};                        % averaged to form BASELINE
cfg.tms.post_blocks     = {'POST1', 'POST2', 'POST3'};             % averaged to form POST

% Trial timing within each recorded sweep
cfg.tms.tms_timings = struct( ...
    'default', struct('tms_time', 2.0064, 'baseline_duration', 0.05));

% 50 Hz mains removal: sinusoid fitted to the pre-TMS window and subtracted
cfg.tms.noise_removal = struct( ...
    'enabled',      true, ...
    'frequency',    50, ...       % Hz
    'window_start', -0.510, ...   % s, relative to TMS
    'window_end',   -0.010, ...   % s, relative to TMS
    'per_subject',  struct());    % subject-specific overrides (none used)

% Trials with pre-stimulus peak-to-peak EMG above this are excluded (mV)
cfg.tms.bg_emg_thresh = struct('APB', 0.03, 'ADM', 0.03);

% IO curves: Boltzmann fitted to log10 MEP; RMT = intensity at 200 uV
cfg.tms.fit_to_mean   = true;          % fit to per-intensity means (true) or all trials
cfg.tms.rmt_threshold = log10(200);    % response criterion, log10(uV)
cfg.tms.io_exclusions = {};            % {Subject, Muscle, Block, {TrialTypes}}; none used

% Strength-duration (SDTC / rheobase) fitting
cfg.tms.sdtc = struct( ...
    'waveform_file', fullfile(cfg.dirs.resources, 'ctms_wvfrm_2025.mat'), ... % measured cTMS E-field waveforms
    'tau_m0',   200e-6, ...   % initial time constant estimate (s)
    'tau_m_lb', 10e-6, ...    % lower bound (s)
    'tau_m_ub', 1e-3, ...     % upper bound (s)
    'mt_b0',    10, ...       % initial rheobase estimate (%MSO)
    'mt_b_lb',  1, ...        % lower bound
    'mt_b_ub',  5000, ...     % upper bound
    'pw_indices', [1 3 4 5]); % waveforms in the file used for 30/60/90/120 us

% Figure export settings used by the TMS pipeline
cfg.tms.fig = struct( ...
    'visibility', 'off', ...  % don't pop figures up during batch runs
    'format',     '-dpng', ...
    'dpi',        1200, ...
    'fontsize',   8, ...
    'save_pdf',   true);
cfg.tms.run_qc_plots = true;  % per-subject IO / SD curve plots in preprocessing

%% Behavioural task parameters
cfg.behaviour.gravity = 9.80665;          % m/s^2
cfg.behaviour.baseline_window    = 0.1;   % s, start of trial used for offset correction
cfg.behaviour.peak_search_window = 0.7;   % s, window before the negative peak searched for the positive peak
% Epochs (20 trials; 5 per practice block) are set in utils.extract_epoched_data

cfg.behaviour.block_names = {'baseline', 'practice1', 'practice2', 'practice3', ...
                             'retention1', 'retention24_nf', 'retention24_f'};
cfg.behaviour.block_codes = {'B', 'P1', 'P2', 'P3', 'R1', 'R24-NF', 'R24-F'};

% Trials removed for equipment artefacts (voltage spikes)
cfg.behaviour.exclude_trials = struct( ...
    'S10', 121, ...
    'S17', 321, ...
    'S37', [1, 39, 45, 55, 70, 76, 183, 187, 189, 193, 195, 202, 203, 219]);

% Trial-level raw data plots (QC): 'all', 'none', or e.g. {'S1', 'S5'}
cfg.behaviour.plot_trial_subjects = 'none';
cfg.behaviour.run_qc_plots = true;        % per-subject learning curves in epoch_trials

%% Brain-behaviour parameters
cfg.bb.mep_pulse_widths = [30, 60, 90, 120];  % per-PW MEP amplitudes (sensitivity analyses)

%% Summary
fprintf('Project root: %s\n', cfg.dirs.root);
fprintf('Participants: %d (%s)\n', numel(cfg.subjects), strjoin(cfg.subjects, ', '));
fprintf('Excluded from group analyses: %s\n', strjoin(cfg.excluded_subjects, ', '));

clear out_dirs i nl nl_file
