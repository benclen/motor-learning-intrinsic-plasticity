function [corrected_signal, baseline_amp, base_window] = ...
    CalculateBaseline(emg_data, times, Fs, params)
%% CALCULATEBASELINE Perform baseline correction and amplitude calculation

% Find TMS pulse index
tms_idx = find(times >= params.tms_time, 1);

% Calculate baseline window
base_window = struct();
base_window.start = tms_idx - round((params.baseline_duration + 0.005)*Fs);
base_window.end   = tms_idx - round(0.005*Fs);

% Validate window indices against the signal length (dimension 1)
base_window.start = max(1, base_window.start);
base_window.end   = min(size(emg_data, 1), base_window.end); % <-- FIX 1: Use dimension 1

% Define the baseline slice
baseline_slice = emg_data(base_window.start:base_window.end);

% Calculate baseline value (mean of the slice)
baseline_val = mean(baseline_slice); % <-- FIX 2: No dimension needed

% Perform baseline correction
corrected_signal = emg_data - baseline_val;

% Calculate baseline amplitude from the corrected baseline period
baseline_amp = peak2peak(corrected_signal(base_window.start:base_window.end)); % <-- FIX 3: No dimension needed
end