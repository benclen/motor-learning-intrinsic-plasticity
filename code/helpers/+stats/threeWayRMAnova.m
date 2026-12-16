function results = threeWayRMAnova(dataset, config, factors, responseVar, options)
    % threeWayRMAnova: 3-way repeated measures ANOVA for within-subject designs.
    %   Mirrors stats.twRMAnova but with correct column-to-design alignment
    %   for three within-subject factors.
    %   Returns the same fields as stats.twRMAnova, including effects (partial eta
    %   squared per effect; stats.partialEtaSquared).

    arguments
        dataset table
        config struct
        factors (1,3) cell
        responseVar {mustBeTextScalar}
        options.suppressPostHoc (1,1) logical = false
    end

    results = struct();

    if ismember('FitSuccess', dataset.Properties.VariableNames)
        n_total = height(dataset);
        dataset = dataset(dataset.FitSuccess == 1, :);
        n_excluded = n_total - height(dataset);
        if n_excluded > 0
            fprintf('\nExcluded %d rows with FitSuccess == false from analysis.\n', n_excluded);
        end
    end

    for fi = 1:length(factors)
        if ~iscategorical(dataset.(factors{fi}))
            dataset.(factors{fi}) = categorical(dataset.(factors{fi}));
        end
    end
    if ~iscategorical(dataset.Subject)
        dataset.Subject = categorical(dataset.Subject);
    end

    %% Pivot to wide format
    subjects = unique(dataset.Subject);
    nSubj = numel(subjects);

    levels1 = unique(dataset.(factors{1}));
    levels2 = unique(dataset.(factors{2}));
    levels3 = unique(dataset.(factors{3}));
    nLevels = numel(levels1) * numel(levels2) * numel(levels3);

    pivotVals = NaN(nSubj, nLevels);
    rmColNames = strings(1, nLevels);

    % Build WithinDesign with the SAME nested-loop order as the pivot
    W1 = repmat(levels1(1), nLevels, 1);
    W2 = repmat(levels2(1), nLevels, 1);
    W3 = repmat(levels3(1), nLevels, 1);

    idx = 1;
    for i = 1:numel(levels1)
        for j = 1:numel(levels2)
            for k = 1:numel(levels3)
                colName = sprintf('%s_%s_%s', string(levels1(i)), string(levels2(j)), string(levels3(k)));
                rmColNames(idx) = colName;
                W1(idx) = levels1(i);
                W2(idx) = levels2(j);
                W3(idx) = levels3(k);
                for s = 1:nSubj
                    rowIdx = find(dataset.Subject == subjects(s) & ...
                                  dataset.(factors{1}) == levels1(i) & ...
                                  dataset.(factors{2}) == levels2(j) & ...
                                  dataset.(factors{3}) == levels3(k));
                    if isempty(rowIdx)
                        warning('Missing data for subject %s in combination %s.', ...
                            string(subjects(s)), colName);
                    else
                        pivotVals(s, idx) = dataset.(responseVar)(rowIdx(1));
                    end
                end
                idx = idx + 1;
            end
        end
    end

    WideTable = array2table(pivotVals, 'VariableNames', cellstr(rmColNames));
    WideTable.Subject = subjects;
    WideTable = movevars(WideTable, 'Subject', 'Before', 1);

    WithinDesign = table(W1, W2, W3, 'VariableNames', factors);

    if height(WideTable) < 2
        error('Insufficient data after pivoting. Check your data structure.');
    end

    %% Fit RM model
    rmCols = WideTable.Properties.VariableNames(2:end);
    rm = fitrm(WideTable, sprintf('%s-%s ~ 1', rmCols{1}, rmCols{end}), 'WithinDesign', WithinDesign);

    anovaFormula = strjoin(factors, '*');
    ranovatbl = ranova(rm, 'WithinModel', anovaFormula);

    %% Mauchly's test
    needsMauchly = any(cellfun(@(f) numel(unique(WithinDesign.(f))), factors) > 2);
    if needsMauchly
        try
            mauchlyTbl = mauchly(rm);
            W    = mauchlyTbl.W(1);
            chi2 = mauchlyTbl.ChiStat(1);
            df_m = mauchlyTbl.DF(1);
            p_m  = mauchlyTbl.pValue(1);
            if p_m < 0.05
                flag = ' [VIOLATED — report GG-corrected values]';
            else
                flag = ' [ok — sphericity assumed]';
            end
            fprintf('\nMauchly''s Test of Sphericity (overall): W = %.3f, chi^2(%d) = %.3f, p = %.4f%s\n', ...
                W, df_m, chi2, p_m, flag);
        catch ME
            fprintf('  Mauchly''s test failed: %s\n', ME.message);
        end
    end

    fprintf('\n=== 3-Way RM ANOVA (within-subject factors: %s) ===\n', anovaFormula);
    disp(ranovatbl);

    % Effect summary with partial eta squared (see stats.partialEtaSquared)
    effects = stats.partialEtaSquared(ranovatbl);
    disp(effects);

    %% Post-hoc comparisons (unless suppressed)
    postHocResults = {};
    if ~options.suppressPostHoc
        rowNames = ranovatbl.Properties.RowNames;

        % Main effects
        for fi = 1:3
            f = factors{fi};
            rowIdx = find(contains(rowNames, f) & ~contains(rowNames, 'Error'), 1);
            if ~isempty(rowIdx) && ranovatbl.pValue(rowIdx) < 0.05
                try
                    postHocResults{end+1} = struct('factor', f, 'results', multcompare(rm, f));
                catch ME
                    fprintf('Warning: Post-hoc failed for %s: %s\n', f, ME.message);
                end
            end
        end

        % 2-way interactions
        for fi = 1:3
            for fj = (fi+1):3
                intRow = find(contains(rowNames, factors{fi}) & contains(rowNames, factors{fj}) & ~contains(rowNames, 'Error'), 1);
                if ~isempty(intRow) && ranovatbl.pValue(intRow) < 0.05
                    try
                        postHocResults{end+1} = struct('factor', [factors{fi} '_by_' factors{fj}], ...
                            'results', multcompare(rm, factors{fi}, 'By', factors{fj}));
                    catch ME
                        fprintf('Warning: Post-hoc failed for %s by %s: %s\n', factors{fi}, factors{fj}, ME.message);
                    end
                    try
                        postHocResults{end+1} = struct('factor', [factors{fj} '_by_' factors{fi}], ...
                            'results', multcompare(rm, factors{fj}, 'By', factors{fi}));
                    catch ME
                        fprintf('Warning: Post-hoc failed for %s by %s: %s\n', factors{fj}, factors{fi}, ME.message);
                    end
                end
            end
        end

        % 3-way interaction
        threeWayRow = find(contains(rowNames, factors{1}) & contains(rowNames, factors{2}) & contains(rowNames, factors{3}) & ~contains(rowNames, 'Error'), 1);
        if ~isempty(threeWayRow) && ranovatbl.pValue(threeWayRow) < 0.05
            for fi = 1:3
                others = setdiff(1:3, fi);
                try
                    postHocResults{end+1} = struct('factor', sprintf('%s_by_%s_%s', factors{fi}, factors{others(1)}, factors{others(2)}), ...
                        'results', multcompare(rm, factors{fi}, 'By', factors(others)));
                catch ME
                    fprintf('Warning: Post-hoc failed for 3-way decomposition on %s: %s\n', factors{fi}, ME.message);
                end
            end
        end
    end

    results.ranovaOutput = ranovatbl;
    results.effects = effects;
    results.postHocResults = postHocResults;
    results.WideTable = WideTable;
    results.WithinDesign = WithinDesign;
    results.rmModel = rm;
end
