%% si_tables.m - Write Supplementary Tables S1-S9 as CSV
% Writes results/tables/tableS1.csv ... tableS9.csv with the values shown in the SI
% tables, unrounded (the SI rounds them for display). Each CSV has a Panel column
% matching the table's panels. Nothing is computed here: every value is read from the
% stats saved by the analysis scripts.
%
%   S1  SDTC ANOVAs: primary, single pre-training baseline, MAD exclusion  (sdtc_rheobase_stats)
%   S2  Rheobase ANOVAs: the same                                          (sdtc_rheobase_stats)
%   S3  RMT % change, Time x Muscle x PulseWidth ANOVA                     (rmt_stats)
%   S4  MEP ANOVAs: pre vs post, time course, by pulse width               (mep_stats)
%   S5  MEP ANOVAs after MAD exclusion                                     (mep_stats)
%   S6  Primary brain-behaviour correlations: A learning rate, B 1 h retention
%   S7  Each MEP pulse width vs A learning rate, B 1 h retention (APB)
%   S8  Partial correlations with each MEP pulse width as covariate (APB)
%   S9  Correlations with 24 h retention: A with feedback, B without
%
% ANOVA columns: Effect, F, df1, df2, P, P_GG (NaN for 1-df effects, the SI's "--"),
% eta_p2 (partial eta squared). All come from the `effects` table that
% stats.twRMAnova / stats.threeWayRMAnova save with each ANOVA.
% Correlation columns: rho (or partial rho), 95% bootstrap CI, P, P_FDR (where the SI
% reports one), leave-one-out min and max, N.

if ~exist('cfg', 'var'), config; end

fprintf('\n=== Writing SI tables ===\n');

out_dir = cfg.dirs.results.tables;
r_tms = cfg.dirs.results.tms.stats;
r_bb = cfg.dirs.results.brain_behaviour.stats;

load(fullfile(r_tms, 'sdtc_stats.mat'), 'sdtcStats');
load(fullfile(r_tms, 'mep_stats.mat'), 'mepStats');
load(fullfile(r_tms, 'rmt_stats.mat'), 'rmtStats');
temp = load(fullfile(r_bb, 'learning_rate_correlations.mat'));  lr = temp.all_stats;
ret = load(fullfile(r_bb, 'retention_correlations.mat'));

%% S1, S2: SDTC and rheobase
for measure = {'SDTC', 'Rheobase'}
    m = measure{1};
    s = sdtcStats.(m);
    tbl = [ ...
        anovaRows(s.Collapsed_Interaction_Norm.ANOVA, 'A. Primary; pre vs post (2x2)');
        anovaRows(s.Normalized.ANOVA,                 'A. Primary; time course (2x4)');
        anovaRows(s.Collapsed_Interaction_Norm_PRE2.ANOVA, 'B. Single pre-training baseline; pre vs post (2x2)');
        anovaRows(s.Normalized_PRE2.ANOVA,                 'B. Single pre-training baseline; time course (2x4)');
        anovaRows(sdtcStats.sensitivity.(m).Collapsed_Interaction_Norm.ANOVA, 'C. MAD outlier exclusion; pre vs post (2x2)');
        anovaRows(sdtcStats.sensitivity.(m).Normalized.ANOVA,                 'C. MAD outlier exclusion; time course (2x4)')];
    if strcmp(m, 'SDTC'), name = 'tableS1'; else, name = 'tableS2'; end
    writeTable(tbl, out_dir, name);
end

%% S3: RMT
writeTable(anovaRows(rmtStats.PercentChange.Omnibus, 'Time x Muscle x PulseWidth'), out_dir, 'tableS3');

%% S4, S5: MEP amplitude
tbl = [ ...
    anovaRows(mepStats.Pooled.ANOVA_2x2, 'A. Pulse-width-averaged; pre vs post (2x2)');
    anovaRows(mepStats.Pooled.ANOVA_2x4, 'B. Pulse-width-averaged; time course (2x4)');
    anovaRows(mepStats.PerPW.ANOVA_3way, 'C. By pulse width (2x4x4)')];
writeTable(tbl, out_dir, 'tableS4');

tbl = [ ...
    anovaRows(mepStats.sensitivity.Pooled.ANOVA_2x2, 'A. Pulse-width-averaged; pre vs post (2x2)');
    anovaRows(mepStats.sensitivity.Pooled.ANOVA_2x4, 'B. Pulse-width-averaged; time course (2x4)')];
writeTable(tbl, out_dir, 'tableS5');

%% S6: primary brain-behaviour correlations
measures_zo = {'sdtc', 'SDTC'; 'rheobase', 'Rheobase'; 'mep_pooled', 'MEP'};
partials = {'sdtc_vs_%s_ctrl_mep_pooled', 'SDTC | MEP'; 'rheobase_vs_%s_ctrl_mep_pooled', 'Rheobase | MEP';
            'mep_pooled_vs_%s_ctrl_sdtc', 'MEP | SDTC'; 'mep_pooled_vs_%s_ctrl_rheobase', 'MEP | Rheobase'};

rows = {};
for muscle = cfg.muscles
    mu = muscle{1};
    for k = 1:size(measures_zo, 1)
        rows(end+1, :) = corrRow('A. Learning rate', mu, 'Zero-order', measures_zo{k, 2}, ...
            lr.slope_mean_results.(sprintf('%s_%s_vs_slope_mean', mu, measures_zo{k, 1})), false); %#ok<SAGROW>
    end
    for k = 1:size(partials, 1)
        rows(end+1, :) = corrRow('A. Learning rate', mu, 'Partial', partials{k, 2}, ...
            lr.partial_mean_results.(sprintf(['%s_' partials{k, 1}], mu, 'slope_mean')), true); %#ok<SAGROW>
    end
end
for muscle = cfg.muscles
    mu = muscle{1};
    for k = 1:size(measures_zo, 1)
        rows(end+1, :) = corrRow('B. 1 h retention', mu, 'Zero-order', measures_zo{k, 2}, ...
            ret.primary_results.(sprintf('%s_abs_%s_vs_r1', mu, measures_zo{k, 1})), false); %#ok<SAGROW>
    end
end
writeTable(corrTable(rows), out_dir, 'tableS6');

%% S7: each MEP pulse width (APB, uncorrected)
rows = {};
for pw = cfg.bb.mep_pulse_widths
    rows(end+1, :) = corrRow('A. Learning rate', 'APB', 'Zero-order', sprintf('MEP PW%d', pw), ...
        lr.pw_zero_results.(sprintf('APB_mep_pw%d_vs_slope_mean', pw)), false); %#ok<SAGROW>
end
for pw = cfg.bb.mep_pulse_widths
    rows(end+1, :) = corrRow('B. 1 h retention', 'APB', 'Zero-order', sprintf('MEP PW%d', pw), ...
        ret.pw_sens_results.(sprintf('APB_abs_mep_pw%d_vs_r1', pw)), false); %#ok<SAGROW>
end
writeTable(removevars(corrTable(rows), 'P_FDR'), out_dir, 'tableS7');

%% S8: partials with each MEP pulse width as covariate (APB, uncorrected)
rows = {};
for pw = cfg.bb.mep_pulse_widths
    for v = {'sdtc', 'SDTC'; 'rheobase', 'Rheobase'}'
        rows(end+1, :) = corrRow(sprintf('Covariate MEP PW%d', pw), 'APB', 'Partial', ...
            sprintf('%s | MEP PW%d', v{2}, pw), ...
            lr.pw_covar_results.(sprintf('APB_%s_vs_slope_mean_ctrl_mep%d', v{1}, pw)), true); %#ok<SAGROW>
    end
end
writeTable(removevars(corrTable(rows), 'P_FDR'), out_dir, 'tableS8');

%% S9: 24 h retention (uncorrected, as reported)
rows = {};
for fb = {'A. With feedback', 'r24f'; 'B. Without feedback', 'r24nf'}'
    results = ret.([fb{2} '_results']);
    for muscle = cfg.muscles
        mu = muscle{1};
        for k = 1:size(measures_zo, 1)
            rows(end+1, :) = corrRow(fb{1}, mu, 'Zero-order', measures_zo{k, 2}, ...
                results.(sprintf('%s_abs_%s_vs_%s', mu, measures_zo{k, 1}, fb{2})), false); %#ok<SAGROW>
        end
    end
end
writeTable(removevars(corrTable(rows), 'P_FDR'), out_dir, 'tableS9');

fprintf('SI tables written to %s\n', out_dir);


%% ========== LOCAL FUNCTIONS ==========

function tbl = anovaRows(anova, panel)
%ANOVAROWS The saved effects table of one ANOVA, laid out as in the SI.
%   Reads anova.effects (F, df1, df2, P, P_GG, eta_p2). Only presentation changes here:
%   the factor Block is renamed Time, factors within an effect and the effects
%   themselves follow the SI order (Time, Muscle, PulseWidth; main effects first), and
%   P_GG is blanked for 1-df effects, where it doesn't apply.
    factor_order = {'Time', 'Muscle', 'PulseWidth'};
    tbl = anova.effects;

    sort_key = zeros(height(tbl), 4);
    for i = 1:height(tbl)
        parts = strsplit(strrep(tbl.Effect{i}, 'Block', 'Time'), ':');
        [~, idx] = ismember(parts, factor_order);
        [idx, order] = sort(idx);
        tbl.Effect{i} = strjoin(parts(order), ' x ');
        sort_key(i, :) = [numel(parts), idx, zeros(1, 3 - numel(idx))];
    end
    tbl.P_GG(tbl.df1 == 1) = NaN;

    [~, row_order] = sortrows(sort_key);
    tbl = tbl(row_order, :);
    tbl = addvars(tbl, repmat({panel}, height(tbl), 1), 'Before', 1, 'NewVariableNames', 'Panel');
end

function row = corrRow(panel, muscle, kind, variable, res, is_partial)
%CORRROW One correlation result as a table row
    if is_partial
        row = {panel, muscle, kind, variable, res.partial_rho, res.partial_rho_ci(1), res.partial_rho_ci(2), ...
            res.partial_p, res.partial_p_fdr, res.loo_min, res.loo_max, res.n};
    else
        row = {panel, muscle, kind, variable, res.spearman_rho, res.rho_ci(1), res.rho_ci(2), ...
            res.spearman_p, res.spearman_p_fdr, res.loo_min, res.loo_max, res.n};
    end
end

function tbl = corrTable(rows)
    tbl = cell2table(rows, 'VariableNames', {'Panel', 'Muscle', 'Analysis', 'Variable', ...
        'rho', 'CI_lo', 'CI_hi', 'P', 'P_FDR', 'LOO_min', 'LOO_max', 'N'});
end

function writeTable(tbl, out_dir, name)
    writetable(tbl, fullfile(out_dir, [name '.csv']));
    fprintf('  %s.csv (%d rows)\n', name, height(tbl));
end
