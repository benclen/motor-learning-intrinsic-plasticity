function [slope, intercept] = theilSenFit(x, y)
% theilSenFit - Theil-Sen robust line (median of all pairwise slopes)
%
% Used for the fitted lines in the brain-behaviour scatter panels (Fig. 4, Ext. Data
% Figs 3-4).
%
% Inputs:   x, y  - column vectors, no NaNs
% Outputs:  slope - median of (y(j)-y(i)) / (x(j)-x(i)) over all pairs with x(j) ~= x(i)
%           intercept - median of y - slope * x

    n = length(x);
    slopes = NaN(n*(n-1)/2, 1);
    k = 0;
    for i = 1:n-1
        for j = i+1:n
            if x(j) ~= x(i)
                k = k + 1;
                slopes(k) = (y(j) - y(i)) / (x(j) - x(i));
            end
        end
    end
    slope = median(slopes(1:k));
    intercept = median(y - slope * x);
end
