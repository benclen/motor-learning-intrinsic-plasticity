%% run_all.m - Reproduce every result and figure in the paper, in order
% This file is the single place that defines the run order.
% Each stage is a script: it loads its inputs from results/ and saves its
% outputs back to results/, so any stage can also be run on its own after
% config.m (variables stay in the workspace for inspection).
%
% Behaviour runs first: compute_change_scores identifies the non-learners that every
% later stage excludes (results/behaviour/data/non_learners.csv). On a fresh project
% config.m warns that this file doesn't exist yet; that is expected.
%
% The model (Fig. 5) is Python and is run separately: see model/README.md.

clear; close all; clc;
run(fullfile(fileparts(mfilename('fullpath')), 'config.m'));

%% Stage toggles (set false to skip a stage and reuse its saved outputs)
run_behaviour_preprocessing = true;
run_behaviour_analysis      = true;
run_tms_preprocessing       = true;   % slow (~35 min): reads every raw TMS trial
run_tms_analysis            = true;
run_brain_behaviour         = true;
run_figures                 = true;

%% 1. Behaviour preprocessing   (code/behaviour/preprocessing)
if run_behaviour_preprocessing
    extract_peaks           % raw accelerometer -> processed_peaks
    epoch_trials            % processed_peaks   -> epoched_data
    compute_change_scores   % epoched_data      -> behavioural_change_scores, non_learners
end

%% 2. Behaviour analysis        (code/behaviour/analysis)
if run_behaviour_analysis
    training_stats          % Fig 2a, epoch ANOVA
    retention_stats         % Fig 2b
    learning_rate_stats     % learning rate (slopes), slope ANOVA
    behaviour_correlations  % Fig 2c,d (needs learning_rate_stats)
end

%% 3. TMS preprocessing         (code/tms/preprocessing)
if run_tms_preprocessing
    extract_meps            % raw trials       -> MEP_table
    fit_io_curves           % MEP_table        -> boltzmann_fits, RMT_table
    fit_strength_duration   % RMT_table        -> SDTC_table
end

%% 4. TMS analysis              (code/tms/analysis)
if run_tms_analysis
    sdtc_rheobase_stats         % Fig 3a-d, Tables S1-S2
    mep_stats                   % Fig 3e-f, Tables S4-S5
    rmt_stats                   % Ext Data Fig 2, Table S3
    sdtc_rheobase_relationship  % Ext Data Fig 1
    criterion_sensitivity       % Supp Fig S1
    model_targets               % observed targets read by the model (Fig 5)
end

%% 5. Brain-behaviour           (code/brain_behaviour)
if run_brain_behaviour
    build_dataset               % merged change scores + learning rates -> correlation_data
    learning_rate_correlations  % Fig 4, Ext Data Fig 3a,b,d,e, Tables S6A, S7A, S8
    retention_correlations      % Ext Data Fig 4, Tables S6B, S7B, S9
    intrinsic_vs_mep            % Ext Data Fig 3c,f
end

%% 6. Figures and SI tables     (code/figures/; panels to results/figures, tables to results/tables)
if run_figures
    fig1_methods                  % Fig 1c (waveforms, example S-D curve)
    fig2_behaviour                % Fig 2a-d
    fig3_neurophysiology          % Fig 3a-f
    fig4_learning_rate            % Fig 4a-f
    figED1_sdtc_rheobase          % Ext Data Fig 1a,b
    figED2_rmt                    % Ext Data Fig 2a,b
    figED3_partial_correlations   % Ext Data Fig 3a-f
    figED4_retention              % Ext Data Fig 4a-f
    figS1_criterion               % Supp Fig S1a,b
    close all
    si_tables                     % Supp Tables S1-S9 as CSV
end

fprintf('\n=== run_all complete ===\n');
