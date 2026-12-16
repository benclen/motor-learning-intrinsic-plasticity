function pvals_adjusted = holmBonferroni(pvals)
% holmBonferroni - Applies Holm-Bonferroni sequential correction to p-values
%
% The Holm-Bonferroni method is a step-down procedure that controls the
% family-wise error rate (FWER) while being less conservative than the
% standard Bonferroni correction.
%
% Algorithm:
%   1. Sort p-values in ascending order
%   2. For the i-th smallest p-value (out of m tests):
%      adjusted_p = min(p_i * (m - i + 1), 1)
%   3. Enforce monotonicity: adjusted p-values cannot decrease
%
% Inputs:
%   pvals - Vector of unadjusted p-values (can be any orientation)
%
% Outputs:
%   pvals_adjusted - Vector of Holm-Bonferroni adjusted p-values
%                    (same size and orientation as input)
%
% Example:
%   pvals = [0.01, 0.04, 0.03, 0.005];
%   pvals_adj = holmBonferroni(pvals);
%   % Original:  [0.01,   0.04,   0.03,   0.005]
%   % Adjusted:  [0.03,   0.08,   0.06,   0.02]
%
% Reference:
%   Holm, S. (1979). A simple sequentially rejective multiple test procedure.
%   Scandinavian Journal of Statistics, 6(2), 65-70.

% Store original size and orientation
original_size = size(pvals);
pvals = pvals(:);  % Convert to column vector

% Get number of tests
m = length(pvals);

% Initialize output
pvals_adjusted = nan(m, 1);

% Get sorting indices
[pvals_sorted, sort_idx] = sort(pvals, 'ascend');

% Apply Holm-Bonferroni correction
for i = 1:m
    % Adjusted p-value = p * (m - rank + 1)
    % where rank is the position in the sorted list (1 = smallest)
    pvals_adjusted(sort_idx(i)) = min(pvals_sorted(i) * (m - i + 1), 1);
end

% Enforce monotonicity: adjusted p-values should not decrease as raw p-values increase
% Work through the original sorted order
adjusted_sorted = pvals_adjusted(sort_idx);
for i = 2:m
    if adjusted_sorted(i) < adjusted_sorted(i-1)
        adjusted_sorted(i) = adjusted_sorted(i-1);
    end
end

% Map back to original order
pvals_adjusted(sort_idx) = adjusted_sorted;

% Restore original size and orientation
pvals_adjusted = reshape(pvals_adjusted, original_size);

end
