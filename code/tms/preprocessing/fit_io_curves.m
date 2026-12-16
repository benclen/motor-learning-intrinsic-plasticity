%% fit_io_curves.m - Fit input-output (IO) curves and derive resting motor threshold
% For every participant x muscle x block x pulse width:
%   1. log10-transforms MEP amplitude (uV) and flags high-background trials
%      (pre-stimulus peak-to-peak EMG > cfg.tms.bg_emg_thresh), which are excluded
%   2. fixes the Boltzmann plateaus per participant x muscle x block (pooled over
%      pulse widths and intensities):
%        floor   = 5th percentile of log10 pre-stimulus EMG (BaselineEMG)
%        ceiling = 95th percentile of log10 MEP amplitude
%   3. fits the Boltzmann sigmoid to the mean log10 MEP at each intensity
%   4. RMT = intensity where the fitted curve crosses log10(200 uV)
%
% Input:   results/tms/data/MEP_table.mat           (from extract_meps)
% Output:  results/tms/data/MEP_table.mat           (re-saved with MEPlog and HighBG columns)
%          results/tms/data/boltzmann_fits.mat      (fit coefficients and goodness of fit)
%          results/tms/data/RMT_table.mat           (one RMT per participant x muscle x block x PW)
%          results/tms/qc/io_curves/           (per-participant IO curve plots, optional)

if ~exist('cfg', 'var'), config; end

fprintf('\n=== Fitting IO curves ===\n');

%% Load MEP table
if ~exist('MEP_table', 'var')
    load(fullfile(cfg.dirs.results.tms.data, 'MEP_table.mat'), 'MEP_table');
end
fprintf('MEP_table: %d rows\n', height(MEP_table));

%% Log-transform MEP amplitudes: mV -> log10(uV)
MEP_table.MEPlog = log10(MEP_table.MEPAmplitude / 0.001);

%% Flag high background EMG trials
MEP_table.HighBG = false(height(MEP_table), 1);
for muscle = fieldnames(cfg.tms.bg_emg_thresh)'
    muscleIdx = strcmp(MEP_table.Muscle, muscle{1});
    threshold = cfg.tms.bg_emg_thresh.(muscle{1});
    MEP_table.HighBG(muscleIdx & MEP_table.BaselineEMG > threshold) = true;
end
n_excluded = sum(MEP_table.HighBG);
fprintf('Flagged %d trials with high background EMG (%.1f%%)\n', n_excluded, 100*n_excluded/height(MEP_table));

%% Floor and ceiling per Subject x Muscle x Block (pooled across pulse widths)
groups = unique(MEP_table(:, {'Subject', 'Muscle', 'Block'}));
floor_ceiling = table();

for i = 1:height(groups)
    subj  = groups.Subject{i};
    musc  = groups.Muscle{i};
    block = groups.Block{i};

    idx_all = strcmp(MEP_table.Subject, subj) & ...
              strcmp(MEP_table.Muscle, musc) & ...
              strcmp(MEP_table.Block, block) & ...
              ~MEP_table.HighBG;

    % Floor: 5th percentile of pre-stimulus EMG, in log10 uV
    baseline_emg = MEP_table.BaselineEMG(idx_all);
    baseline_emg = baseline_emg(baseline_emg > 0);
    floor_log = prctile(log10(baseline_emg / 0.001), 5);

    % Ceiling: 95th percentile of MEP amplitude, in log10 uV
    ceiling_log = prctile(MEP_table.MEPlog(idx_all), 95);

    % Same floor/ceiling for every pulse width in this group
    pws = unique(MEP_table.PulseWidth(idx_all));
    for j = 1:numel(pws)
        floor_ceiling = [floor_ceiling; {subj, musc, block, pws(j), floor_log, ceiling_log}]; %#ok<AGROW>
    end
end
floor_ceiling.Properties.VariableNames = {'Subject', 'Muscle', 'Block', 'PulseWidth', 'floor', 'ceiling'};
fprintf('Floor/ceiling calculated for %d groups\n', height(floor_ceiling));

%% Fit Boltzmann curves and calculate RMT
groups = unique(MEP_table(:, {'Subject', 'Muscle', 'Block', 'PulseWidth'}));
fprintf('Fitting %d curves...\n', height(groups));

boltzmann_fits = table();
RMT_table = table();

for i = 1:height(groups)
    Subject    = groups.Subject(i);
    Muscle     = groups.Muscle(i);
    Block      = groups.Block(i);
    PulseWidth = groups.PulseWidth(i);

    if mod(i, 100) == 0
        fprintf('  %d/%d curves fitted\n', i, height(groups));
    end

    % Trials for this curve, excluding high background
    idx_mep = strcmp(MEP_table.Subject, Subject) & ...
              strcmp(MEP_table.Muscle, Muscle) & ...
              strcmp(MEP_table.Block, Block) & ...
              MEP_table.PulseWidth == PulseWidth;
    mep_data = MEP_table(idx_mep, :);
    mep_data = mep_data(~mep_data.HighBG, :);

    % Optional trial-type exclusions (none used in the paper)
    for ex = 1:size(cfg.tms.io_exclusions, 1)
        if strcmp(cfg.tms.io_exclusions{ex, 1}, Subject) && ...
           strcmp(cfg.tms.io_exclusions{ex, 2}, Muscle) && ...
           strcmp(cfg.tms.io_exclusions{ex, 3}, Block)
            mep_data = mep_data(~ismember(mep_data.TrialType, cfg.tms.io_exclusions{ex, 4}), :);
        end
    end

    fc_idx = find(strcmp(floor_ceiling.Subject, Subject) & ...
                  strcmp(floor_ceiling.Muscle, Muscle) & ...
                  strcmp(floor_ceiling.Block, Block) & ...
                  floor_ceiling.PulseWidth == PulseWidth, 1, 'first');

    % NaN unless the fit succeeds
    fit_min = NaN; fit_max = NaN; spread = NaN; x50 = NaN;
    RMT = NaN; rsquare = NaN; dfe = NaN; adjrsquare = NaN;

    if cfg.tms.fit_to_mean
        mean_mep_data = groupsummary(mep_data, 'Power', 'mean', 'MEPlog');
        x_data = mean_mep_data.Power;
        y_data = mean_mep_data.mean_MEPlog;
    else
        x_data = mep_data.Power;
        y_data = mep_data.MEPlog;
    end

    % Need at least 4 intensities to fit
    if height(x_data) >= 4 && ~isempty(fc_idx)
        try
            [fit_result, gof] = utils.FitBoltzmann_log(x_data, y_data, ...
                floor_ceiling.floor(fc_idx), floor_ceiling.ceiling(fc_idx));

            coeffs = coeffvalues(fit_result);   % [max, min, spread, x50]
            fit_max = coeffs(1);
            fit_min = coeffs(2);
            spread  = coeffs(3);
            x50     = coeffs(4);

            % Invert the Boltzmann at the response criterion
            RMT = x50 - spread * log((fit_max - fit_min) / (cfg.tms.rmt_threshold - fit_min) - 1);
            if ~isreal(RMT)
                RMT = NaN;   % criterion outside the fitted range
            end

            rsquare = gof.rsquare;
            dfe = gof.dfe;
            adjrsquare = gof.adjrsquare;
        catch
            fprintf('    Warning: fit failed for %s %s %s PW=%d\n', Subject{1}, Muscle{1}, Block{1}, PulseWidth);
        end
    end

    boltzmann_fits = [boltzmann_fits; {Subject, Muscle, Block, PulseWidth, fit_min, fit_max, spread, x50, rsquare, dfe, adjrsquare}]; %#ok<AGROW>
    RMT_table = [RMT_table; {Subject, Muscle, Block, PulseWidth, RMT}]; %#ok<AGROW>
end

boltzmann_fits.Properties.VariableNames = {'Subject', 'Muscle', 'Block', 'PulseWidth', 'min', 'max', 'spread', 'x50', 'rsquare', 'dfe', 'adjrsquare'};
RMT_table.Properties.VariableNames = {'Subject', 'Muscle', 'Block', 'PulseWidth', 'RMT'};
fprintf('Fitted %d curves (%d without a valid RMT)\n', height(boltzmann_fits), sum(isnan(RMT_table.RMT)));

%% Save
utils.SaveResults(struct('MEP_table', MEP_table, 'boltzmann_fits', boltzmann_fits, ...
                         'RMT_table', RMT_table), cfg.dirs.results.tms.data);

%% QC plots: one figure of IO curves per participant
if cfg.tms.run_qc_plots
    plots.PlotIOCurves(MEP_table, boltzmann_fits, RMT_table, cfg);
end

fprintf('=== IO curve fitting complete ===\n');
