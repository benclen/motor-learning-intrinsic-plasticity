%% sdtc_rheobase_relationship.m - Did training change the SDTC-rheobase slope?
% Paper: Results (complementary analysis), Extended Data Fig. 1, Methods
%        "SDTC-rheobase correlations".
%
% One pre value (BL = mean of PRE1, PRE2) and one post value (POST = mean of
% POST1-3) per participant and muscle. Linear mixed-effects model, fitted by ML:
%
%   SDTC ~ Rheobase_c * Timepoint * Muscle + (1 + Rheobase_c | Subject)
%
%   Rheobase_c = rheobase centred on the grand mean (both muscles, both timepoints)
%   Timepoint: BL (reference), POST;  Muscle: ADM (reference), APB
%   Falls back to a random intercept only if the random-slope fit is singular.
%
% Inference:
%   Likelihood-ratio test of the 3-way Rheobase_c x Timepoint x Muscle term (1 df)
%   Per-muscle pre-to-post slope change (delta beta):
%     ADM = Rheobase_c:Timepoint_POST coefficient
%     APB = Rheobase_c:Timepoint_POST + 3-way coefficient, SE from the coefficient
%           covariance, t-test on the model's residual df
%
% Input:   results/tms/data/SDTC_table.mat
% Output:  results/tms/stats/sdtc_rheobase_lme.mat (sdtcRh: statistics; lme_full and
%          lme_tbl are saved too so the ED Fig. 1 script can draw model fits)

if ~exist('cfg', 'var'), config; end

fprintf('\n=== SDTC-rheobase relationship (LME) ===\n');

load(fullfile(cfg.dirs.results.tms.data, 'SDTC_table.mat'), 'SDTC_table');
SDTC_raw = SDTC_table(~ismember(SDTC_table.Subject, cfg.excluded_subjects), :);
if iscategorical(SDTC_raw.Block), SDTC_raw.Block = string(SDTC_raw.Block); end

muscles = cfg.muscles;
post_blocks = {'POST1', 'POST2', 'POST3'};
timepoints = {'BL', 'POST'};
alpha = 0.05;

%% Long table: one BL and one POST row per participant x muscle
rows = {};
for m = 1:numel(muscles)
    muscle = muscles{m};
    muscle_data = SDTC_raw(strcmp(SDTC_raw.Muscle, muscle), :);
    subjects = unique(muscle_data.Subject);
    for s = 1:numel(subjects)
        subj_data = muscle_data(strcmp(muscle_data.Subject, subjects{s}), :);
        bl_mask = ismember(subj_data.Block, {'PRE1', 'PRE2'});
        post_mask = ismember(subj_data.Block, post_blocks);
        if sum(bl_mask) < 2 || sum(post_mask) < 3, continue; end   % need all five blocks
        rows{end+1} = {subjects{s}, muscle, 'BL', ...
            mean(subj_data.SDTC(bl_mask), 'omitnan'), mean(subj_data.Rheobase(bl_mask), 'omitnan')}; %#ok<SAGROW>
        rows{end+1} = {subjects{s}, muscle, 'POST', ...
            mean(subj_data.SDTC(post_mask)), mean(subj_data.Rheobase(post_mask))}; %#ok<SAGROW>
    end
end
lme_tbl = cell2table(vertcat(rows{:}), 'VariableNames', {'Subject', 'Muscle', 'Timepoint', 'SDTC', 'Rheobase'});
lme_tbl.Timepoint = categorical(lme_tbl.Timepoint, timepoints, 'Ordinal', false);
lme_tbl.Muscle = categorical(lme_tbl.Muscle, {'ADM', 'APB'});   % ADM = reference

rheo_grand_mean = mean(lme_tbl.Rheobase);
lme_tbl.Rheobase_c = lme_tbl.Rheobase - rheo_grand_mean;
n_subjects = numel(unique(lme_tbl.Subject));
fprintf('N = %d participants, %d rows; rheobase grand mean %.2f %%MSO\n', n_subjects, height(lme_tbl), rheo_grand_mean);

%% Fit the full model (random slopes if possible)
used_random_slopes = true;
try
    lme_full = fitlme(lme_tbl, 'SDTC ~ Rheobase_c * Timepoint * Muscle + (1 + Rheobase_c | Subject)');
    psi = covarianceParameters(lme_full);
    if any(diag(psi{1}) < 1e-6)
        error('singular');
    end
catch
    fprintf('Random slopes singular: using random intercept only.\n');
    lme_full = fitlme(lme_tbl, 'SDTC ~ Rheobase_c * Timepoint * Muscle + (1 | Subject)');
    used_random_slopes = false;
end
if used_random_slopes, re_str = '(1 + Rheobase_c | Subject)'; else, re_str = '(1 | Subject)'; end

%% LRT: does the 3-way interaction improve fit?
lme_no3way = fitlme(lme_tbl, sprintf('SDTC ~ Rheobase_c*Timepoint + Rheobase_c*Muscle + Timepoint*Muscle + %s', re_str));
lrt = compare(lme_no3way, lme_full);
lrt_3way_chi2 = lrt.LRStat(2);
lrt_3way_df = lrt.deltaDF(2);
lrt_3way_p = lrt.pValue(2);
fprintf('LRT 3-way: chi2(%d) = %.2f, p = %.4f\n', lrt_3way_df, lrt_3way_chi2, lrt_3way_p);

%% Per-muscle slope change (delta beta)
fe = fixedEffects(lme_full);
fe_names = lme_full.CoefficientNames;
fe_cov = lme_full.CoefficientCovariance;

i_rheo        = strcmp(fe_names, 'Rheobase_c');
i_icpt        = strcmp(fe_names, '(Intercept)');
i_tp          = strcmp(fe_names, 'Timepoint_POST');
i_apb         = strcmp(fe_names, 'Muscle_APB');
i_rheo_apb    = contains(fe_names, 'Rheobase_c') & contains(fe_names, 'Muscle_APB') & ~contains(fe_names, 'Timepoint');
i_rheo_tp     = find(contains(fe_names, 'Rheobase_c') & contains(fe_names, 'Timepoint_POST') & ~contains(fe_names, 'Muscle'));
i_3way        = find(contains(fe_names, 'Rheobase_c') & contains(fe_names, 'Timepoint_POST') & contains(fe_names, 'Muscle_APB'));
i_tp_apb      = strcmp(fe_names, 'Timepoint_POST:Muscle_APB') | strcmp(fe_names, 'Muscle_APB:Timepoint_POST');

per_muscle = struct();
for m = 1:numel(muscles)
    muscle = muscles{m};
    if strcmp(muscle, 'APB')
        bl_slope = fe(i_rheo) + fe(i_rheo_apb);
        bl_intercept = fe(i_icpt) + fe(i_apb);
        slope_change = fe(i_rheo_tp) + fe(i_3way);
        se_change = sqrt(fe_cov(i_rheo_tp, i_rheo_tp) + fe_cov(i_3way, i_3way) + 2*fe_cov(i_rheo_tp, i_3way));
        t_change = slope_change / se_change;
        p_change = 2 * tcdf(-abs(t_change), lme_full.DFE);
        post_intercept = fe(i_icpt) + fe(i_apb) + fe(i_tp) + sum(fe(i_tp_apb));
    else
        bl_slope = fe(i_rheo);
        bl_intercept = fe(i_icpt);
        slope_change = fe(i_rheo_tp);
        se_change = lme_full.Coefficients.SE(i_rheo_tp);
        t_change = lme_full.Coefficients.tStat(i_rheo_tp);
        p_change = lme_full.Coefficients.pValue(i_rheo_tp);
        post_intercept = fe(i_icpt) + fe(i_tp);
    end
    per_muscle.(muscle) = struct('bl_slope', bl_slope, 'bl_intercept', bl_intercept, ...
        'post_slope', bl_slope + slope_change, 'post_intercept', post_intercept, ...
        'slope_change', slope_change, 'slope_change_se', se_change, ...
        'slope_change_t', t_change, 'slope_change_p', p_change);
    fprintf('  %s: delta beta = %.3f (SE %.3f), t = %.2f, p = %.4f\n', muscle, slope_change, se_change, t_change, p_change);
end

%% Save
fe_ci = coefCI(lme_full, 'Alpha', alpha);
sdtcRh = struct( ...
    'rheo_grand_mean', rheo_grand_mean, 'n_subjects', n_subjects, ...
    'used_random_slopes', used_random_slopes, ...
    'fe_names', {fe_names}, 'fe_estimates', fe, 'fe_se', lme_full.Coefficients.SE, ...
    'fe_ci', fe_ci, 'fe_t', lme_full.Coefficients.tStat, 'fe_p', lme_full.Coefficients.pValue, ...
    'fe_cov', fe_cov, ...
    'lrt_3way_chi2', lrt_3way_chi2, 'lrt_3way_df', lrt_3way_df, 'lrt_3way_p', lrt_3way_p, ...
    'R2_ordinary', lme_full.Rsquared.Ordinary, 'R2_adjusted', lme_full.Rsquared.Adjusted, ...
    'per_muscle', per_muscle);
save(fullfile(cfg.dirs.results.tms.stats, 'sdtc_rheobase_lme.mat'), 'sdtcRh', 'lme_full', 'lme_tbl');
fprintf('\nSaved sdtc_rheobase_lme.mat\n');
fprintf('=== SDTC-rheobase relationship complete ===\n');
