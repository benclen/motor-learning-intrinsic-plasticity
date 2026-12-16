function effects = partialEtaSquared(ranovatbl)
% partialEtaSquared - Effect summary with partial eta squared from a ranova table
%
% Called by stats.twRMAnova and stats.threeWayRMAnova, which save the result as the
% `effects` field of their output. The paper reports partial eta squared, which ranova
% does not give, so it is computed here from the ranova table. The ANOVA itself is
% unaffected.
%
% For each effect, ranova gives an '(Intercept):<factors>' row and a matching
% 'Error(<factors>)' row:
%   eta_p2 = SS_effect / (SS_effect + SS_error)   (equivalently F*df1 / (F*df1 + df2))
%
% Input:   ranovatbl - table returned by ranova
% Output:  effects   - one row per effect, in ranova's order:
%            Effect  factor names as in ranova, e.g. 'Block', 'Block:Muscle'
%            F, df1 (effect), df2 (error), P, P_GG (Greenhouse-Geisser), eta_p2

    names = ranovatbl.Properties.RowNames;
    is_effect = startsWith(names, '(Intercept):');
    n = sum(is_effect);

    Effect = cell(n, 1);
    F = NaN(n, 1);  df1 = NaN(n, 1);  df2 = NaN(n, 1);
    P = NaN(n, 1);  P_GG = NaN(n, 1);  eta_p2 = NaN(n, 1);

    r = 0;
    for i = find(is_effect)'
        r = r + 1;
        factors = extractAfter(names{i}, '(Intercept):');
        err = strcmp(names, ['Error(' factors ')']);
        Effect{r} = factors;
        F(r)      = ranovatbl.F(i);
        df1(r)    = ranovatbl.DF(i);
        df2(r)    = ranovatbl.DF(err);
        P(r)      = ranovatbl.pValue(i);
        P_GG(r)   = ranovatbl.pValueGG(i);
        eta_p2(r) = ranovatbl.SumSq(i) / (ranovatbl.SumSq(i) + ranovatbl.SumSq(err));
    end

    effects = table(Effect, F, df1, df2, P, P_GG, eta_p2);
end
