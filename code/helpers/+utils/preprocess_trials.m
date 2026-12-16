function [corrected_data, baseline_offset] = preprocess_trials(trial_data, fs, baseline_window)
%PREPROCESS_TRIALS Apply baseline correction to accelerometer data
%   Inputs:
%       trial_data - 1D vector of acceleration data (g-force)
%       fs - sampling frequency (Hz)
%       baseline_window - duration of baseline window (seconds)
%   Outputs:
%       corrected_data - baseline-corrected data (g-force)
%       baseline_offset - calculated baseline offset (g-force)

% Calculate number of samples for baseline window
baseline_samples = round(baseline_window * fs);

% Ensure we don't exceed trial length
baseline_samples = min(baseline_samples, length(trial_data));

% Calculate baseline offset as mean of initial window
baseline_offset = mean(trial_data(1:baseline_samples));

% Subtract baseline from entire trial
corrected_data = trial_data - baseline_offset;

end
