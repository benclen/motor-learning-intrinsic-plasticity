function cleaned_data = RemoveMainsNoise(emg_data, times, tms_time, noise_params)
%% REMOVEMAINSNOISE Removes 50 Hz mains noise from EMG data using configurable window
% 
% Inputs:
%   emg_data     - EMG signal vector
%   times        - Time vector corresponding to EMG data
%   tms_time     - Time of TMS pulse
%   noise_params - Structure with fields:
%                  .frequency - Mains frequency (default: 50 Hz)
%                  .window_start - Start time relative to TMS (default: -0.510 s)
%                  .window_end   - End time relative to TMS (default: -0.010 s)
%
% Output:
%   cleaned_data - EMG signal with mains noise removed

    % Set default parameters if not provided
    if nargin < 4 || isempty(noise_params)
        noise_params = struct();
    end
    
    % Default values
    if ~isfield(noise_params, 'frequency') || isempty(noise_params.frequency)
        f_noise = 50; % Hz
    else
        f_noise = noise_params.frequency;
    end
    
    if ~isfield(noise_params, 'window_start') || isempty(noise_params.window_start)
        window_start = -0.510; % 510 ms before TMS
    else
        window_start = noise_params.window_start;
    end
    
    if ~isfield(noise_params, 'window_end') || isempty(noise_params.window_end)
        window_end = -0.010; % 10 ms before TMS
    else
        window_end = noise_params.window_end;
    end

    % Handle single-trial or multi-trial data
    if size(emg_data, 1) == 1 || size(emg_data, 2) == 1
        % Single trial - ensure column vector
        emg_data = emg_data(:);
        num_trials = 1;
        single_trial = true;
    else
        % Multi-trial data (trials x time)
        num_trials = size(emg_data, 1);
        single_trial = false;
    end
    
    % Preallocate output
    cleaned_data = zeros(size(emg_data));

    for trial = 1:num_trials
        % Get the current trial's signal
        if single_trial
            signal = emg_data;
        else
            signal = emg_data(trial, :);
        end

        % Define the noise estimation window relative to TMS pulse
        noise_start_time = tms_time + window_start;
        noise_end_time = tms_time + window_end;
        
        % Find indices for the noise estimation window
        noise_idx = (times >= noise_start_time) & (times <= noise_end_time);
        
        % Check if we have sufficient data in the window
        if sum(noise_idx) < 10 % Minimum 10 samples for fitting
            warning('Insufficient data in noise estimation window for trial %d. Skipping noise removal.', trial);
            if single_trial
                cleaned_data = signal;
            else
                cleaned_data(trial, :) = signal;
            end
            continue;
        end
        
        % Extract the segment and corresponding time vector for noise estimation
        segment = signal(noise_idx);
        t_segment = times(noise_idx);

        % Construct the sine and cosine components for fitting
        sin_comp = sin(2 * pi * f_noise * t_segment);
        cos_comp = cos(2 * pi * f_noise * t_segment);

        % Perform least squares fitting to estimate the sine wave parameters
        X = [sin_comp(:), cos_comp(:)];
        params = X \ segment(:); % Solve the system of equations

        % Extract the amplitude and phase from the fit parameters
        amp_estimated = sqrt(params(1)^2 + params(2)^2); % Amplitude
        phase_estimated = atan2(params(2), params(1));   % Phase

        % Generate the 50 Hz noise template for the entire time series
        template = amp_estimated * sin(2 * pi * f_noise * times + phase_estimated);

        % Subtract the estimated noise from the original signal
        if single_trial
            cleaned_data = signal(:) - template(:);
        else
            cleaned_data(trial, :) = signal - template;
        end
    end
end