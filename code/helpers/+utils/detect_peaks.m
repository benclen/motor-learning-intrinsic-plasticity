function [pos_peak, pos_peak_time, neg_peak, neg_peak_time] = detect_peaks(data, fs, search_window)
%DETECT_PEAKS Detect positive and negative peaks in movement data
%   Inputs:
%       data - baseline-corrected acceleration data (g-force)
%       fs - sampling frequency (Hz)
%       search_window - duration to search before negative peak (seconds)
%   Outputs:
%       pos_peak - positive peak acceleration (g-force)
%       pos_peak_time - time of positive peak (seconds)
%       neg_peak - negative peak acceleration (g-force)
%       neg_peak_time - time of negative peak (seconds)

% Find the most negative peak (movement termination)
[neg_peak, neg_peak_idx] = min(data);
neg_peak_time = (neg_peak_idx - 1) / fs;

% Define search window for positive peak
search_samples = round(search_window * fs);
search_start = max(1, neg_peak_idx - search_samples);
search_end = neg_peak_idx;

% Find maximum positive peak within search window
[pos_peak, pos_peak_idx_relative] = max(data(search_start:search_end));
pos_peak_idx = search_start + pos_peak_idx_relative - 1;
pos_peak_time = (pos_peak_idx - 1) / fs;

end
