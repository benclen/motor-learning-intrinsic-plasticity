function p_fdr = bhFDR(pvals)
% bhFDR - Benjamini-Hochberg false discovery rate adjustment
%
% Used for every brain-behaviour correlation family (one family per muscle; see the
% Methods).
%
% Algorithm (k p-values):
%   1. Sort p-values in ascending order
%   2. For the i-th smallest: adjusted_p = p_i * k / i
%   3. Enforce monotonicity from the largest down, and cap at 1
%
% Input:   pvals - row vector of unadjusted p-values
% Output:  p_fdr - adjusted p-values, same order as the input (row vector)

    k = length(pvals);
    [sorted_p, sort_idx] = sort(pvals);
    bh_adjusted = sorted_p .* k ./ (1:k);
    for i = k-1:-1:1
        bh_adjusted(i) = min(bh_adjusted(i), bh_adjusted(i+1));
    end
    bh_adjusted = min(bh_adjusted, 1);
    p_fdr = NaN(1, k);
    p_fdr(sort_idx) = bh_adjusted;
end
