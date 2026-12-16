%% model_targets.m - Experimental targets for the axon model (Fig. 5)
% Writes the observed values the model is compared against, so the Python model
% reads them from a file instead of hard-coding them.
%
%   d_rheobase_pct / d_sdtc_pct : median within-participant % change, trained
%       muscle (APB), POST (mean of POST1-3) vs BASELINE (mean of PRE1, PRE2).
%       The model matches the rheobase change and reports the accompanying SDTC
%       change (Fig. 5f). The median is used because individual changes are skewed.
%   baseline_sdtc_us : mean and range of BASELINE SDTC over all participants and
%       both muscles, quoted in the Results to show the model's baseline SDTC lies
%       within the observed range.
%
% Input:   results/tms/stats/sdtc_stats.mat, results/tms/data/sdtc_analysis.mat
%          (both from sdtc_rheobase_stats)
% Output:  results/tms/stats/model_targets.json

if ~exist('cfg', 'var'), config; end

load(fullfile(cfg.dirs.results.tms.stats, 'sdtc_stats.mat'), 'sdtcStats');
load(fullfile(cfg.dirs.results.tms.data, 'sdtc_analysis.mat'), 'SDTC_norm');
bl_sdtc = SDTC_norm.SDTC(strcmp(SDTC_norm.Block, 'BASELINE'));   % both muscles
bl_sdtc = bl_sdtc(~isnan(bl_sdtc));

S = sdtcStats.Summary;
targets = struct();
targets.description = ['Observed targets for the axon model: median within-participant % change ' ...
    '(POST vs BASELINE) in the trained muscle (APB), N = ' num2str(S.SDTC.APB.PctChange_N) '.'];
targets.muscle = 'APB';
targets.d_rheobase_pct = S.Rheobase.APB.PctChange_Median;
targets.d_sdtc_pct     = S.SDTC.APB.PctChange_Median;
targets.baseline_sdtc_us = struct('muscles', 'APB and ADM', 'mean', mean(bl_sdtc), ...
    'min', min(bl_sdtc), 'max', max(bl_sdtc));

out_file = fullfile(cfg.dirs.results.tms.stats, 'model_targets.json');
fid = fopen(out_file, 'w');
fprintf(fid, '%s\n', jsonencode(targets, 'PrettyPrint', true));
fclose(fid);

fprintf('\nModel targets (APB): rheobase %+.2f%%, SDTC %+.2f%% (medians); baseline SDTC %.0f us (%.0f-%.0f)\n', ...
    targets.d_rheobase_pct, targets.d_sdtc_pct, targets.baseline_sdtc_us.mean, ...
    targets.baseline_sdtc_us.min, targets.baseline_sdtc_us.max);
fprintf('Saved %s\n', out_file);
