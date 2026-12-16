%% behaviour_correlations.m - Behaviour-behaviour correlations
% Paper: Results (retention and learning rate), Fig. 2c,d.
%
%   Fig. 2c: 1 h retention (abs_R1) vs learning rate (slope_mean), N = 34
%   Fig. 2d: 1 h retention (abs_R1) vs 24 h retention with feedback (abs_R24F), N = 17
%
% Pearson r and an OLS fit (slope, SE, t, p, R^2) for each pair. P values are
% uncorrected, as reported. Non-learners (cfg.excluded_subjects) are excluded.
%
% Input:   results/behaviour/data/behavioural_change_scores.mat, learning_dynamics.mat
% Output:  results/behaviour/stats/behaviour_correlations.mat (behav_corr, one field per pair)

if ~exist('cfg', 'var'), config; end

fprintf('\n=== Behaviour-behaviour correlations ===\n');

%% Load change scores and learning rates, exclude non-learners
temp = load(fullfile(cfg.dirs.results.behaviour.data, 'behavioural_change_scores.mat'));
scores = temp.behav_change_scores;
scores = scores(~ismember(scores.Subject, cfg.excluded_subjects), :);
fprintf('Excluding non-learners (%s): %d subjects\n', strjoin(cfg.excluded_subjects, ', '), height(scores));

temp = load(fullfile(cfg.dirs.results.behaviour.data, 'learning_dynamics.mat'));
ld = temp.learning_dynamics_scores;

% Left join keeps only the participants in scores, so the exclusion carries through
scores_ld = outerjoin(scores, ld(:, {'Subject', 'slope_mean'}), ...
    'Keys', 'Subject', 'MergeKeys', true, 'Type', 'left');

%% Correlation pairs: {x variable, y variable, name}
pairs = {
    'abs_R1', 'slope_mean', 'slopeMean_vs_r1';   % Fig. 2c
    'abs_R1', 'abs_R24F',   'r1_vs_r24f';        % Fig. 2d
};

behav_corr = struct();
for rp = 1:size(pairs, 1)
    x_var = pairs{rp, 1};
    y_var = pairs{rp, 2};

    x = scores_ld.(x_var);
    y = scores_ld.(y_var);
    valid = ~isnan(x) & ~isnan(y);   % R24F exists for the 24 h subsample only
    x = x(valid); y = y(valid);

    fprintf('\n  %s vs %s (N=%d):\n', x_var, y_var, length(x));

    res = computeCorrelationStats(x, y);
    res.x_var = x_var;
    res.y_var = y_var;
    res.subjects = scores_ld.Subject(valid);
    behav_corr.(pairs{rp, 3}) = res;

    fprintf('    Pearson:   r=%.3f  p=%s\n', res.pearson_r, formatPval(res.pearson_p));
    fprintf('    OLS:       beta=%.3f  SE=%.3f  t=%.2f  p=%s  R^2=%.2f\n', ...
        res.ols_slope, res.ols_se, res.ols_t, formatPval(res.ols_p), res.ols_R2);
end

%% Save
output_file = fullfile(cfg.dirs.results.behaviour.stats, 'behaviour_correlations.mat');
save(output_file, 'behav_corr');
fprintf('\nSaved: %s\n', output_file);

%% ========================================================================
%  LOCAL FUNCTIONS
%  ========================================================================

function res = computeCorrelationStats(x, y)
    [r_p, p_p] = corr(x, y, 'Type', 'Pearson');

    ols_mdl = fitlm(x, y);
    ols_coef = ols_mdl.Coefficients;

    res = struct(...
        'n', length(x), ...
        'pearson_r', r_p, ...
        'pearson_p', p_p, ...
        'ols_slope', ols_coef.Estimate(2), ...
        'ols_se', ols_coef.SE(2), ...
        'ols_t', ols_coef.tStat(2), ...
        'ols_p', ols_coef.pValue(2), ...
        'ols_R2', ols_mdl.Rsquared.Ordinary);
end

function s = formatPval(p)
    if p < 0.001
        s = '< .001';
    else
        s = sprintf('%.3f', p);
    end
end
