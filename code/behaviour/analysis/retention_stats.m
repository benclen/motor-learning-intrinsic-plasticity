%% retention_stats.m - Retention at 1 h and 24 h compared with baseline
% Paper: Results (short- and long-term retention), Fig. 2b.
%
% Paired t-tests of baseline against each retention block, each using the participants
% who have both (R1: N = 34; R24-NF and R24+FB: N = 17), Holm-corrected across the three.
%
% Non-learners (cfg.excluded_subjects) are excluded.
%
% Input:   results/behaviour/data/epoched_data.mat
% Output:  results/behaviour/stats/retention_stats.mat (retention_results, and comp_data /
%          comp_subjects: the paired values plotted in Fig. 2b),
%          retention_ttest_results.csv

if ~exist('cfg', 'var'), config; end

fprintf('\n' + string(repmat('=', 1, 50)) + '\n');
fprintf('RETENTION ANALYSIS\n');
fprintf(string(repmat('=', 1, 50)) + '\n');

%% Load epoched data, exclude non-learners
load(fullfile(cfg.dirs.results.behaviour.data, 'epoched_data.mat'), 'epoched_data');
epoched_data = epoched_data(~ismember(epoched_data.SubjectID, cfg.excluded_subjects), :);
fprintf('Excluding non-learners: %s\n', strjoin(cfg.excluded_subjects, ', '));

%% Paired t-tests vs baseline
[retention_results, comp_data, comp_subjects] = stats.retention_ttests(epoched_data, cfg.dirs.results.behaviour.stats);

fprintf('\nSUMMARY OF RETENTION FINDINGS:\n');
fprintf('------------------------------\n');
sig_comps = retention_results(retention_results.sig_holm == 1, :);
if height(sig_comps) > 0
    for i = 1:height(sig_comps)
        r = sig_comps(i, :);
        fprintf('-> %s: t(%d) = %.2f, p_holm = %.4f, d = %.2f (n=%d)\n', ...
            r.comparison{1}, r.df, r.t_stat, r.p_holm, r.cohens_d, r.n);
    end
else
    fprintf('-> No significant retention effects (Holm-corrected)\n');
end

%% Save
save(fullfile(cfg.dirs.results.behaviour.stats, 'retention_stats.mat'), ...
    'retention_results', 'comp_data', 'comp_subjects');
fprintf('\nSaved: %s\n', fullfile(cfg.dirs.results.behaviour.stats, 'retention_stats.mat'));
