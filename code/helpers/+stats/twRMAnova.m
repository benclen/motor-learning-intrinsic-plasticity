function twRMAnovaResults = twRMAnova(dataset, config, factors, responseVar, options)
    % twRMAnova: Runs repeated measures ANOVA on the given dataset.
    %   dataset: table in long format with Subject, Muscle, and factor columns
    %   config: configuration structure
    %   factors: cell array of 1 or 2 factors to pivot (e.g., {'Block'} for Time or {'Block', 'PulseWidth'} for Time×PulseWidth)
    %            For 3-factor designs use stats.threeWayRMAnova.
    %   responseVar: string naming the response variable
    %   options.suppressPostHoc: logical, if true skip post-hoc comparisons (default false)
    %   Returns a struct: ranovaOutput (the ranova table), effects (F, df, P, P_GG and
    %   partial eta squared per effect; stats.partialEtaSquared), postHocResults,
    %   WideTable, WithinDesign, rmModel.

    arguments
        dataset table
        config struct
        factors cell
        responseVar {mustBeTextScalar}
        options.suppressPostHoc (1,1) logical = false
    end

    twRMAnovaResults = struct();

    if numel(factors) > 2
        error('twRMAnova:tooManyFactors', ...
            'twRMAnova supports 1 or 2 within-subject factors (%d given). Use stats.threeWayRMAnova for 3-factor designs.', ...
            numel(factors));
    end

    % Pre-filter for failed fits if FitSuccess column exists
    if ismember('FitSuccess', dataset.Properties.VariableNames)
        n_total = height(dataset);
        dataset = dataset(dataset.FitSuccess == 1, :);
        n_excluded = n_total - height(dataset);
        if n_excluded > 0
            fprintf('\nExcluded %d rows with FitSuccess == false from analysis.\n', n_excluded);
        end
    end
    
    % Convert factor columns and Subject to categorical for == compatibility
    for fi = 1:length(factors)
        if ~iscategorical(dataset.(factors{fi}))
            dataset.(factors{fi}) = categorical(dataset.(factors{fi}));
        end
    end
    if ~iscategorical(dataset.Subject)
        dataset.Subject = categorical(dataset.Subject);
    end

    % Pivot data using all factors (e.g., Time x Muscle)
    WideTable = pivotData(dataset, factors, responseVar);
    
    if isempty(WideTable) || height(WideTable) < 2
        error('Insufficient data after pivoting. Check your data structure.');
    end
    
    % Build WithinDesign based on all factors
    [WithinDesign, anovaFormula] = buildWithinDesign(dataset, factors);
    
    % Fit the repeated-measures model and run ANOVA
    [rm, ranovatbl, postHocResults] = runRMANOVA(WideTable, WithinDesign, anovaFormula, factors, options.suppressPostHoc);
    
    fprintf('\n=== %d-Way RM ANOVA (within-subject factors: %s) ===\n', length(factors), anovaFormula);
    disp(ranovatbl);

    % Effect summary with partial eta squared (see stats.partialEtaSquared)
    effects = stats.partialEtaSquared(ranovatbl);
    disp(effects);

    if ~isempty(postHocResults)
        fprintf('Post-hoc comparisons:\n');
        for i = 1:length(postHocResults)
            fprintf('  %s:\n', postHocResults{i}.factor);
            disp(postHocResults{i}.results);
        end
    end
    
    twRMAnovaResults.ranovaOutput = ranovatbl;
    twRMAnovaResults.effects = effects;
    twRMAnovaResults.postHocResults = postHocResults;
    twRMAnovaResults.WideTable = WideTable;
    twRMAnovaResults.WithinDesign = WithinDesign;
    twRMAnovaResults.rmModel = rm;
end

function [WithinDesign, anovaFormula] = buildWithinDesign(data, factors)
    % buildWithinDesign: Creates WithinDesign table and ANOVA formula
    
    if length(factors) == 1
        % Single factor design
        factorLevels = unique(data.(factors{1}));
        WithinDesign = table(factorLevels, 'VariableNames', factors);
        anovaFormula = factors{1};
    else
        % Two-factor design. meshgrid gives F1 slow-varying / F2 fast-varying,
        % matching the column order produced by pivotData.
        factor1Levels = unique(data.(factors{1}));
        factor2Levels = unique(data.(factors{2}));
        [F1, F2] = meshgrid(factor1Levels, factor2Levels);
        WithinDesign = table(F1(:), F2(:), 'VariableNames', factors);
        anovaFormula = strjoin(factors, '*');
    end
end

function [rm, ranovatbl, postHocResults] = runRMANOVA(WideTable, WithinDesign, anovaFormula, factors, suppressPostHoc)
    % runRMANOVA: Fits RM model, runs ANOVA, and optionally performs post-hoc tests

    % Fit the repeated-measures model
    rmColNames = WideTable.Properties.VariableNames(2:end);
    rm = fitrm(WideTable, sprintf('%s-%s ~ 1', rmColNames{1}, rmColNames{end}), 'WithinDesign', WithinDesign);

    % Run ANOVA
    ranovatbl = ranova(rm, 'WithinModel', anovaFormula);

    % Mauchly's test of sphericity (overall) — only when at least one factor has >2 levels.
    % Note: mauchly(rm) tests the full within-subject covariance structure. Per-effect GG
    % corrections are already reported in the ranova table above.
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

    % Perform post-hoc comparisons for significant effects (unless suppressed)
    postHocResults = {};
    if suppressPostHoc
        return;
    end
    rowNames = ranovatbl.Properties.RowNames;

    % Check main effects
    for fi = 1:length(factors)
        f = factors{fi};
        % Find the ranova row for this factor (e.g., '(Intercept):Block')
        rowIdx = find(contains(rowNames, f) & ~contains(rowNames, 'Error'), 1);
        if ~isempty(rowIdx) && ranovatbl.pValue(rowIdx) < 0.05
            try
                postHocResult = multcompare(rm, f);
                postHocResults{end+1} = struct('factor', f, 'results', postHocResult);
            catch ME
                fprintf('Warning: Post-hoc failed for %s: %s\n', f, ME.message);
            end
        end
    end

    % Check 2-way interactions
    for fi = 1:length(factors)
        for fj = (fi+1):length(factors)
            interactionRow = find(contains(rowNames, factors{fi}) & contains(rowNames, factors{fj}) & ~contains(rowNames, 'Error'), 1);
            if ~isempty(interactionRow) && ranovatbl.pValue(interactionRow) < 0.05
                try
                    ph1 = multcompare(rm, factors{fi}, 'By', factors{fj});
                    postHocResults{end+1} = struct('factor', [factors{fi} '_by_' factors{fj}], 'results', ph1);
                catch ME
                    fprintf('Warning: Post-hoc failed for %s by %s: %s\n', factors{fi}, factors{fj}, ME.message);
                end
                try
                    ph2 = multcompare(rm, factors{fj}, 'By', factors{fi});
                    postHocResults{end+1} = struct('factor', [factors{fj} '_by_' factors{fi}], 'results', ph2);
                catch ME
                    fprintf('Warning: Post-hoc failed for %s by %s: %s\n', factors{fj}, factors{fi}, ME.message);
                end
            end
        end
    end

end



function WideTable = pivotData(data, factors, responseVar)
    % pivotData: Converts long-format data into wide-format based on the given factors.
    %
    %   data: a table that includes 'Subject' and the response variable.
    %   factors: cell array of strings indicating which factors to pivot by.
    %   responseVar: string, name of the response variable (e.g., 'SDTC').
    %
    % Returns a table with one row per subject and columns corresponding to each
    % combination of factor levels.
    
    subjects = unique(data.Subject);
    nSubj = numel(subjects);
    
    if length(factors) == 1
        % Single factor design
        levels1 = unique(data.(factors{1}));
        nLevels = numel(levels1);
        
        % Preallocate matrix for pivoted data
        pivotVals = NaN(nSubj, nLevels);
        
        % Create column names based on factor levels
        rmColNames = strings(1, nLevels);
        for i = 1:numel(levels1)
            colName = string(levels1(i));
            rmColNames(i) = colName;
            for s = 1:nSubj
                % Find row index matching the subject and current factor level
                rowIdx = find(data.Subject == subjects(s) & ...
                              data.(factors{1}) == levels1(i));
                if isempty(rowIdx)
                    warning('Missing data for subject %s in level %s.', ...
                        string(subjects{s}), colName);
                    % Value remains as NaN
                else
                    pivotVals(s, i) = data.(responseVar)(rowIdx(1)); % take the first match
                end
            end
        end
        
    else
        % Two-factor design
        levels1 = unique(data.(factors{1}));
        levels2 = unique(data.(factors{2}));
        nLevels = numel(levels1) * numel(levels2);

        % Preallocate matrix for pivoted data
        pivotVals = NaN(nSubj, nLevels);

        % Create column names based on factor levels
        rmColNames = strings(1, nLevels);
        idx = 1;
        for i = 1:numel(levels1)
            for j = 1:numel(levels2)
                colName = sprintf('%s_%s', string(levels1(i)), string(levels2(j)));
                rmColNames(idx) = colName;
                for s = 1:nSubj
                    % Find row index matching the subject and current factor levels
                    rowIdx = find(data.Subject == subjects(s) & ...
                                  data.(factors{1}) == levels1(i) & ...
                                  data.(factors{2}) == levels2(j));
                    if isempty(rowIdx)
                        warning('Missing data for subject %s in combination %s.', ...
                            string(subjects{s}), colName);
                        % Value remains as NaN
                    else
                        pivotVals(s, idx) = data.(responseVar)(rowIdx(1)); % take the first match
                    end
                end
                idx = idx + 1;
            end
        end
    end

    % Convert the pivoted matrix into a table and add the Subject column first.
    WideTable = array2table(pivotVals, 'VariableNames', cellstr(rmColNames));
    WideTable.Subject = subjects;
    WideTable = movevars(WideTable, 'Subject', 'Before', 1);
end
