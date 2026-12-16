%% extract_meps.m - Extract MEP amplitudes from the raw TMS-EMG trial files
% For every participant, block (PRE1-POST3) and trial:
%   1. reads the EMG (APB, ADM) and TMS trigger channels
%   2. removes 50 Hz mains noise (sinusoid fitted to -510 to -10 ms, subtracted)
%   3. baseline-corrects using the mean of the -55 to -5 ms pre-stimulus window,
%      and records the peak-to-peak EMG in that window (BaselineEMG)
%   4. measures peak-to-peak MEP amplitude 15-50 ms after the pulse, plus onset latency
%
% Input:   data/<id>/tms/<block>/<block>_T<n>.mat
% Output:  results/tms/data/MEP_table.mat (+ .csv): one row per trial x muscle

if ~exist('cfg', 'var'), config; end

fprintf('\n=== Extracting MEPs ===\n');

% Synergy files contain objects that can't be re-created outside Synergy;
% MATLAB loads them as uint32 and warns. They aren't needed.
warning('off', 'MATLAB:load:cannotInstantiateLoadedVariable');

rows = {};

for s = 1:numel(cfg.subjects)
    subject = cfg.subjects{s};
    fprintf('--- %s (%d/%d) ---\n', subject, s, numel(cfg.subjects));

    for b = 1:numel(cfg.tms.blocks)
        block = cfg.tms.blocks{b};
        block_path = fullfile(cfg.dirs.data, subject, 'tms', block);
        if ~exist(block_path, 'dir')
            error('Block folder not found: %s', block_path);
        end

        files = dir(fullfile(block_path, sprintf('%s_T*.mat', block)));
        if isempty(files)
            error('No trial files found in %s', block_path);
        end
        fprintf('  %s: %d trials\n', block, numel(files));

        for f = 1:numel(files)
            fname = files(f).name;
            trial = sscanf(fname, sprintf('%s_T%%d.mat', block));

            %% Load trial
            try
                S = load(fullfile(block_path, fname));
                requiredFields = {'Data', 'DataChannelNames', 'TrialNum', 'TrialType', 'BlockInfo'};
                if ~all(isfield(S, requiredFields))
                    fprintf('    Warning: missing fields in %s. Skipping trial %d.\n', fname, trial);
                    continue;
                end
            catch
                fprintf('    Warning: error loading %s. Skipping trial %d.\n', fname, trial);
                continue;
            end

            %% Stimulus parameters: look up this trial's type in the cTMS settings table
            try
                current_trial_type = S.TrialType;
                cTMSSets = S.BlockInfo.cTMSSets;
                COL_TRIAL_TYPE = 1;   % e.g. 'PW90-100' (pulse width - % of preliminary RMT)
                COL_POWER = 2;        % stimulator output (% MSO)
                COL_PHASE1_DUR = 6;   % pulse width (us)

                row_idx = strcmp(cTMSSets(:, COL_TRIAL_TYPE), current_trial_type);
                if sum(row_idx) ~= 1
                    fprintf('    Warning: TrialType "%s" not unique in trial %d. Skipping.\n', current_trial_type, trial);
                    continue;
                end
                power = cTMSSets{row_idx, COL_POWER};
                pulse_width = cTMSSets{row_idx, COL_PHASE1_DUR};
            catch ME
                fprintf('    Warning: stimulus parameters failed for trial %d: %s. Skipping.\n', trial, ME.message);
                continue;
            end

            %% EMG channels and TMS trigger
            [emg_apb, emg_adm, tms_trigger, times, Fs] = PreprocessEMG(S.Data, S.DataChannelNames);

            trigger_threshold = 2.5;   % V; trigger is a ~5 V pulse
            trigger_index = find(tms_trigger > trigger_threshold, 1, 'first');
            if isempty(trigger_index)
                fprintf('    Warning: no TMS trigger in trial %d. Recording NaN.\n', trial);
                tms_time = NaN;
                trigger_detected = false;
            else
                tms_time = times(trigger_index);
                trigger_detected = true;
            end

            params = cfg.tms.tms_timings.default;   % TMS time + baseline window length
            noise_params = cfg.tms.noise_removal;

            %% Each muscle
            for m = 1:numel(cfg.muscles)
                muscle = cfg.muscles{m};
                switch muscle
                    case 'APB', emg = emg_apb;
                    case 'ADM', emg = emg_adm;
                    otherwise,  error('Unknown muscle: %s', muscle);
                end

                if trigger_detected
                    if noise_params.enabled
                        emg = utils.RemoveMainsNoise(emg, times, tms_time, noise_params);
                    end
                    [bc, base_amp, base_win] = utils.CalculateBaseline(emg, times, Fs, params);
                    mep = MEPanalysis(bc, times, Fs, tms_time, base_win);

                    tms_detected = ~isnan(mep.amp);
                    rows(end+1, :) = {string(subject), string(muscle), string(block), ...
                        S.TrialNum, string(current_trial_type), pulse_width, power, ...
                        base_amp, mep.amp, mep.latency, tms_detected}; %#ok<SAGROW>
                else
                    rows(end+1, :) = {string(subject), string(muscle), string(block), ...
                        S.TrialNum, string(current_trial_type), pulse_width, power, ...
                        NaN, NaN, NaN, false}; %#ok<SAGROW>
                end
            end
        end
    end
end

%% Build and save MEP table
MEP_table = cell2table(rows, 'VariableNames', ...
    {'Subject', 'Muscle', 'Block', 'TrialNumber', 'TrialType', ...
     'PulseWidth', 'Power', 'BaselineEMG', 'MEPAmplitude', ...
     'MEPLatency', 'TMSDetected'});
fprintf('\nMEP table: %d rows\n', height(MEP_table));

utils.SaveResults(struct('MEP_table', MEP_table), cfg.dirs.results.tms.data);

fprintf('=== MEP extraction complete ===\n');

%% ========== LOCAL FUNCTIONS ==========

function [emg_apb, emg_adm, tms_trigger, times, Fs] = PreprocessEMG(Data, DataChannelNames)
    %PREPROCESSEMG Pick out the time, EMG and trigger channels; estimate sampling rate
    iTime       = find(strcmp(DataChannelNames, 'Time'));
    iEMG1       = find(strcmp(DataChannelNames, 'EMG1'));   % APB
    iEMG2       = find(strcmp(DataChannelNames, 'EMG2'));   % ADM
    iTMSTrigger = find(strcmp(DataChannelNames, 'TMS'));
    if isempty(iTime) || isempty(iEMG1) || isempty(iEMG2) || isempty(iTMSTrigger)
        error('One or more required channels (Time, EMG1, EMG2, TMS) not found.');
    end
    times       = Data(:, iTime);
    emg_apb     = Data(:, iEMG1);
    emg_adm     = Data(:, iEMG2);
    tms_trigger = Data(:, iTMSTrigger);
    Fs = 1 / mean(diff(times));
end

function mep_metrics = MEPanalysis(emg_data, times, Fs, tms_time, base_window)
    %MEPANALYSIS MEP amplitude and latency for one baseline-corrected trial
    base_logical = false(1, length(times));
    base_logical(base_window.start:base_window.end) = true;

    [onset, latency, amp, ~, threshold] = ...
        analyseMEP_window(emg_data, times, tms_time, Fs, base_logical);

    mep_metrics = struct('amp', amp, 'latency', latency, 'onset', onset, ...
                         'threshold', threshold, 'tms_time', tms_time);
end

function [mep_onset, mep_latency, mep_amp, windowed_rms, mep_threshold] = ...
    analyseMEP_window(emg_data, times, tms_time, Fs, baseline_window)
    %ANALYSEMEP_WINDOW Onset, latency and peak-to-peak amplitude of one trial

    % Amplitude: peak-to-peak 15-50 ms after TMS
    wstart = find(times >= tms_time + 0.015, 1, 'first');
    wend   = find(times >= tms_time + 0.050, 1, 'first');
    mep_amp = peak2peak(emg_data(wstart:wend));

    % Onset: 3 ms moving RMS exceeds baseline mean + 5 SD for 5 ms,
    % searched from 15 ms to 35 ms after TMS
    rms_samples = round(3/1000 * Fs);
    windowed_rms = sqrt(movmean(emg_data.^2, rms_samples));

    base_vals = windowed_rms(baseline_window);
    mep_threshold = mean(base_vals) + 5*std(base_vals);

    sidx = wstart;
    eidx = find(times >= times(sidx) + 0.02, 1, 'first');
    above = windowed_rms > mep_threshold;
    dur = round(5/1000 * Fs);
    hits = movsum(above(sidx:eidx), [0 dur-1]) == dur;
    idx = find(hits, 1, 'first');

    if ~isempty(idx)
        onset_idx = sidx + idx - 1;
        mep_onset = times(onset_idx);
        mep_latency = mep_onset - tms_time;
    else
        mep_onset = NaN;
        mep_latency = NaN;
    end
end
