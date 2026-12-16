%% rmt_stats.m - Resting motor threshold change and forward strength-duration model
% Paper: Results (RMT unchanged), Extended Data Fig. 2, Supplementary Table S3.
%
% RMT change = % change from BASELINE (mean of PRE1 and PRE2) per participant,
% muscle and pulse width (pct_RMT).
%
%   1. Table S3: 3-way RM-ANOVA Time (POST1-3) x PulseWidth x Muscle on pct_RMT
%   2. ED Fig. 2: pct_RMT averaged over POST1-3, Muscle x PulseWidth RM-ANOVA, and
%      one-sample t-tests against zero per muscle and pulse width
%   3. ED Fig. 2 forward model: each participant's BASELINE and POST (mean of
%      POST1-3) SDTC and rheobase are put back into the leaky-integrator model to
%      predict RMT at each pulse width, giving a predicted % change
%   4. Leave-one-pulse-width-out check of the forward model (not reported in the
%      paper; an out-of-sample test of how well the fitted model predicts RMT)
%
% Input:   results/tms/data/RMT_table.mat, results/tms/data/SDTC_table.mat, data/resources waveforms
% Output:  results/tms/stats/rmt_stats.mat   (rmtStats, including rmtStats.ForwardModel)

if ~exist('cfg', 'var'), config; end

fprintf('\n=== RMT statistics and forward model ===\n');

muscles = cfg.muscles;
post_blocks = {'POST1', 'POST2', 'POST3'};
pulse_widths = cfg.tms.pulse_widths;
rmtStats = struct();

%% Load RMT, exclude non-learners, % change from BASELINE
load(fullfile(cfg.dirs.results.tms.data, 'RMT_table.mat'), 'RMT_table');
RMT_table = RMT_table(~ismember(RMT_table.Subject, cfg.excluded_subjects), :);
if iscategorical(RMT_table.Block), RMT_table.Block = string(RMT_table.Block); end
RMT_table = utils.computeBaselineAverage(RMT_table, {'PRE1', 'PRE2'}, 'BASELINE', true, {'Subject', 'Muscle', 'PulseWidth'});
if iscategorical(RMT_table.Block), RMT_table.Block = string(RMT_table.Block); end
RMT_table = utils.CalculateRelativeChanges(RMT_table, {'Subject', 'Muscle', 'PulseWidth'}, {'RMT'}, {'BASELINE'});

RMT_baseline = RMT_table(~ismember(RMT_table.Block, {'PRE1', 'PRE2'}), :);
RMT_POST     = RMT_table(ismember(RMT_table.Block, post_blocks), :);

%% 1. Table S3: Time x PulseWidth x Muscle on pct_RMT
fprintf('\n--- 3-way RM-ANOVA: Time (POST1-3) x PulseWidth x Muscle ---\n');
rmtStats.PercentChange.Omnibus = stats.threeWayRMAnova(RMT_POST, cfg, {'Block', 'PulseWidth', 'Muscle'}, 'pct_RMT');

%% 2. ED Fig. 2: averaged over POST1-3
% Collapse POST1-3 per participant x muscle x pulse width
subjects = unique(RMT_baseline.Subject);
collapsed_rows = {};
for m = 1:numel(muscles)
    muscle_data = RMT_baseline(strcmp(RMT_baseline.Muscle, muscles{m}), :);
    for s = 1:numel(subjects)
        subj_data = muscle_data(strcmp(muscle_data.Subject, subjects{s}), :);
        for pw = 1:numel(pulse_widths)
            pw_data = subj_data(subj_data.PulseWidth == str2double(pulse_widths{pw}), :);
            bl_row = pw_data(strcmp(pw_data.Block, 'BASELINE'), :);
            if ~isempty(bl_row), collapsed_rows{end+1} = bl_row(1, :); end %#ok<SAGROW>
            post_rows = pw_data(ismember(pw_data.Block, post_blocks), :);
            if ~isempty(post_rows)
                post_row = post_rows(1, :);
                post_row.Block = {'POST'};
                post_row.RMT = mean(post_rows.RMT, 'omitnan');
                post_row.pct_RMT = mean(post_rows.pct_RMT, 'omitnan');
                collapsed_rows{end+1} = post_row; %#ok<SAGROW>
            end
        end
    end
end
RMT_collapsed = vertcat(collapsed_rows{:});

% BASELINE pct_RMT is 0 by definition, so only POST enters: Muscle x PulseWidth
fprintf('\n--- Muscle x PulseWidth RM-ANOVA on POST-averaged pct_RMT ---\n');
RMT_collapsed_post = RMT_collapsed(strcmp(RMT_collapsed.Block, 'POST'), :);
rmtStats.PercentChange.Collapsed.ANOVA = stats.twRMAnova(RMT_collapsed_post, cfg, {'Muscle', 'PulseWidth'}, 'pct_RMT', 'suppressPostHoc', true);

% One-sample t-tests of POST-averaged pct_RMT against 0 (uncorrected)
fprintf('\n--- One-sample t-tests: POST-averaged pct_RMT vs 0 ---\n');
for m = 1:numel(muscles)
    muscle = muscles{m};
    for pw = 1:numel(pulse_widths)
        pw_val = str2double(pulse_widths{pw});
        pw_data = RMT_POST(strcmp(RMT_POST.Muscle, muscle) & RMT_POST.PulseWidth == pw_val, :);
        subjects_pw = unique(pw_data.Subject);
        pooled_pct = NaN(numel(subjects_pw), 1);
        for s = 1:numel(subjects_pw)
            pooled_pct(s) = mean(pw_data.pct_RMT(strcmp(pw_data.Subject, subjects_pw{s})), 'omitnan');
        end
        valid = ~isnan(pooled_pct);
        [~, p, ci, st] = ttest(pooled_pct(valid));
        d = mean(pooled_pct(valid)) / std(pooled_pct(valid));
        rmtStats.PooledPOST.(muscle).OneSampleT.(sprintf('PW%d', pw_val)) = struct( ...
            't', st.tstat, 'df', st.df, 'p', p, 'CohenD', d, 'CI', ci', ...
            'N', sum(valid), 'Mean', mean(pooled_pct(valid)), ...
            'SEM', std(pooled_pct(valid)) / sqrt(sum(valid)));
        fprintf('  %s PW%d: mean = %+.2f%%, t(%d) = %.3f, p = %.4f, dz = %.3f\n', ...
            muscle, pw_val, mean(pooled_pct(valid)), st.df, st.tstat, p, d);
    end
end

%% 3. Forward strength-duration model
fprintf('\n--- Forward model: predicted %% change in RMT ---\n');
load(cfg.tms.sdtc.waveform_file, 'ctms_wvfrm');
fs = ctms_wvfrm.fs;
wvfrms = ctms_wvfrm.wvfrm(:, cfg.tms.sdtc.pw_indices);
pw_vals = ctms_wvfrm.pw(:, cfg.tms.sdtc.pw_indices);
num_pw = numel(pw_vals);

load(fullfile(cfg.dirs.results.tms.data, 'SDTC_table.mat'), 'SDTC_table');
SDTC_table = SDTC_table(~ismember(SDTC_table.Subject, cfg.excluded_subjects), :);
SDTC_table = SDTC_table(SDTC_table.FitSuccess == 1, :);
SDTC_table = utils.computeBaselineAverage(SDTC_table, {'PRE1', 'PRE2'}, 'BASELINE', true);
if iscategorical(SDTC_table.Block), SDTC_table.Block = string(SDTC_table.Block); end

forward = struct();
for m = 1:numel(muscles)
    muscle = muscles{m};
    bl_idx = strcmp(SDTC_table.Muscle, muscle) & strcmp(SDTC_table.Block, 'BASELINE');
    subjects_m = unique(SDTC_table.Subject(bl_idx));
    pred_pct = NaN(numel(subjects_m), num_pw);   % participants x pulse widths

    for s = 1:numel(subjects_m)
        idx_s = strcmp(SDTC_table.Subject, subjects_m{s}) & strcmp(SDTC_table.Muscle, muscle);
        bl = SDTC_table(idx_s & strcmp(SDTC_table.Block, 'BASELINE'), :);
        post = SDTC_table(idx_s & ismember(SDTC_table.Block, post_blocks), :);
        if isempty(bl) || isempty(post), continue; end
        bl_sdtc = bl.SDTC;  bl_rb = bl.Rheobase;
        post_sdtc = mean(post.SDTC, 'omitnan');  post_rb = mean(post.Rheobase, 'omitnan');
        if any(isnan([bl_sdtc bl_rb post_sdtc post_rb])), continue; end

        bl_rmt   = PredictRMT(bl_sdtc, bl_rb, fs, wvfrms);
        post_rmt = PredictRMT(post_sdtc, post_rb, fs, wvfrms);
        pred_pct(s, :) = (post_rmt - bl_rmt) ./ bl_rmt * 100;
    end

    pred_pct = pred_pct(~all(isnan(pred_pct), 2), :);
    forward.(muscle).pred_pct = mean(pred_pct, 1, 'omitnan');
    forward.(muscle).pred_sem = std(pred_pct, 0, 1, 'omitnan') ./ sqrt(sum(~isnan(pred_pct), 1));
    forward.(muscle).n_pred   = size(pred_pct, 1);

    % Observed: POST-averaged pct_RMT, mean and SEM over participants (as in step 2)
    for pw_idx = 1:num_pw
        r = rmtStats.PooledPOST.(muscle).OneSampleT.(sprintf('PW%d', pw_vals(pw_idx)));
        forward.(muscle).obs_pct(pw_idx) = r.Mean;
        forward.(muscle).obs_sem(pw_idx) = r.SEM;
    end

    fprintf('  %s (n = %d):\n', muscle, forward.(muscle).n_pred);
    for pw_idx = 1:num_pw
        fprintf('    PW%3d: predicted %+.2f%% +/- %.2f, observed %+.2f%% +/- %.2f\n', pw_vals(pw_idx), ...
            forward.(muscle).pred_pct(pw_idx), forward.(muscle).pred_sem(pw_idx), ...
            forward.(muscle).obs_pct(pw_idx), forward.(muscle).obs_sem(pw_idx));
    end
end
forward.pulse_widths = pw_vals;
rmtStats.ForwardModel = forward;

%% 4. Leave-one-out check of the forward model (not reported in the paper)
% Out-of-sample test: for each participant, refit SDTC/rheobase from three pulse
% widths (BASELINE and POST separately), predict RMT at the held-out pulse width,
% and compare the predicted % change with the observed % change there.
fprintf('\n--- Forward model: leave-one-pulse-width-out check ---\n');
loo_opts = struct('tau_m0', cfg.tms.sdtc.tau_m0, 'tau_m_lb', cfg.tms.sdtc.tau_m_lb, ...
    'tau_m_ub', cfg.tms.sdtc.tau_m_ub, 'mt_b0', cfg.tms.sdtc.mt_b0, ...
    'mt_b_lb', cfg.tms.sdtc.mt_b_lb, 'mt_b_ub', cfg.tms.sdtc.mt_b_ub, 'display', 'off');

loo = struct();
for m = 1:numel(muscles)
    muscle = muscles{m};
    bl_idx = strcmp(SDTC_table.Muscle, muscle) & strcmp(SDTC_table.Block, 'BASELINE');
    subjects_m = unique(SDTC_table.Subject(bl_idx));
    loo_pred = NaN(numel(subjects_m), num_pw);
    loo_obs  = NaN(numel(subjects_m), num_pw);

    for s = 1:numel(subjects_m)
        idx_s = strcmp(RMT_table.Subject, subjects_m{s}) & strcmp(RMT_table.Muscle, muscle);
        bl_rmts = NaN(1, num_pw);
        post_rmts = NaN(1, num_pw);
        for pw_idx = 1:num_pw
            idx_pw = idx_s & RMT_table.PulseWidth == pw_vals(pw_idx);
            r = RMT_table.RMT(idx_pw & strcmp(RMT_table.Block, 'BASELINE'));
            if ~isempty(r), bl_rmts(pw_idx) = r; end
            r = RMT_table.RMT(idx_pw & ismember(RMT_table.Block, post_blocks));
            if ~isempty(r), post_rmts(pw_idx) = mean(r, 'omitnan'); end
        end
        if any(isnan(bl_rmts)) || any(isnan(post_rmts)), continue; end
        obs_pct = (post_rmts - bl_rmts) ./ bl_rmts * 100;

        for ho = 1:num_pw
            train = setdiff(1:num_pw, ho);
            try
                [bl_tau, bl_rb]     = utils.estTimeConstant(bl_rmts(train)', fs, wvfrms(:, train), loo_opts);
                [post_tau, post_rb] = utils.estTimeConstant(post_rmts(train)', fs, wvfrms(:, train), loo_opts);
            catch
                continue;
            end
            bl_pred   = PredictRMT(bl_tau, bl_rb, fs, wvfrms(:, ho));
            post_pred = PredictRMT(post_tau, post_rb, fs, wvfrms(:, ho));
            loo_pred(s, ho) = (post_pred - bl_pred) / bl_pred * 100;
            loo_obs(s, ho)  = obs_pct(ho);
        end
    end

    valid = ~all(isnan(loo_pred), 2);
    loo_pred = loo_pred(valid, :);
    loo_obs  = loo_obs(valid, :);
    loo.(muscle).pred_pct = mean(loo_pred, 1, 'omitnan');
    loo.(muscle).pred_sem = std(loo_pred, 0, 1, 'omitnan') ./ sqrt(sum(~isnan(loo_pred), 1));
    loo.(muscle).obs_pct  = mean(loo_obs, 1, 'omitnan');
    loo.(muscle).obs_sem  = std(loo_obs, 0, 1, 'omitnan') ./ sqrt(sum(~isnan(loo_obs), 1));
    loo.(muscle).n = sum(valid);

    fprintf('  %s (n = %d):\n', muscle, loo.(muscle).n);
    for pw_idx = 1:num_pw
        fprintf('    PW%3d: predicted %+.2f%% +/- %.2f, observed %+.2f%% +/- %.2f\n', pw_vals(pw_idx), ...
            loo.(muscle).pred_pct(pw_idx), loo.(muscle).pred_sem(pw_idx), ...
            loo.(muscle).obs_pct(pw_idx), loo.(muscle).obs_sem(pw_idx));
    end
end
rmtStats.ForwardModelLOO = loo;

%% Save
save(fullfile(cfg.dirs.results.tms.stats, 'rmt_stats.mat'), 'rmtStats');
fprintf('\nSaved rmt_stats.mat\n');
fprintf('=== RMT statistics complete ===\n');

%% ========== LOCAL FUNCTIONS ==========

function predicted_rmt = PredictRMT(sdtc_us, rheobase, fs, wvfrms)
    %PREDICTRMT Forward leaky-integrator model: threshold at each pulse width
    %   The inverse of utils.estTimeConstant: filter each measured waveform with a
    %   first-order membrane (time constant = SDTC) and scale rheobase by the peak.
    tau_m = sdtc_us * 1e-6;
    b = 1/(1 + 2*tau_m*fs) .* [1 1];
    a = [1 (1 - 2*tau_m*fs)/(1 + 2*tau_m*fs)];
    predicted_rmt = NaN(1, size(wvfrms, 2));
    for pw_idx = 1:size(wvfrms, 2)
        predicted_rmt(pw_idx) = rheobase / max(filter(b, a, wvfrms(:, pw_idx)));
    end
end
