function rounded = round_nearest(w, k, weights, break_ties_decimal_tol)
    % Round relaxed solution w ∈ [0,1]^m, |w| = k to {0,1} solution.
    %
    % If no tie-breaking provided, just take top-k by w.
    % Otherwise, ties broken using original weights.

    if nargin < 3 || isempty(weights) || nargin < 4 || isempty(break_ties_decimal_tol)
        % No tie-breaking: just select top-k of w
        [~, idx] = maxk(w, k);
        rounded = zeros(size(w));
        if k > 0
            rounded(idx) = 1.0;
        end
        return
    end

    % With tie-breaking
    truncated_w = round(w, break_ties_decimal_tol);
    vals = [truncated_w(:), weights(:)]; % m x 2 matrix
    % sortrows descending by w then weight
    [~, sort_idx] = sortrows(vals, [-1, -2]);
    idx = sort_idx(1:k);
    rounded = zeros(size(w));
    if k > 0
        rounded(idx) = 1.0;
    end
end

% function rounded = round_nearest(w, k, weights, break_ties_decimal_tol)
% % ROUND_NEAREST Round a relaxed solution to binary solution
% %
% % Round a solution w to the relaxed problem (w in [0,1]^m, |w| = k) to a
% % solution to the original problem with w_i in {0,1}. Ties between edges
% % are broken based on the original weight.
% %
% % Inputs:
% %   w: A solution in the feasible set for the relaxed problem
% %   k: The number of edges to select
% %   weights: The original weights of the edges to use as a tiebreaker (optional)
% %   break_ties_decimal_tol: tolerance for determining floating point equality (optional)
% %
% % Output:
% %   rounded: A solution in the feasible set for the original problem
% 
%     if nargin < 3 || isempty(weights) || nargin < 4 || isempty(break_ties_decimal_tol)
%         % If there are no tiebreakers, just set the top k elements of w to 1
%         rounded = zeros(size(w));
%         if k > 0
%             [~, sorted_idx] = sort(w, 'descend');
%             idx = sorted_idx(1:k);
%             rounded(idx) = 1.0;
%         end
%         return
%     end
% 
%     % If there are tiebreakers, truncate the selection weights
%     truncated_w = round(w, break_ties_decimal_tol);
% 
%     % Create array with truncated weights and original weights
%     zipped_vals = [truncated_w(:), weights(:)];
% 
%     % Sort by truncated_w (descending), then by weights (descending)
%     [~, sort_idx] = sortrows(zipped_vals, [-1, -2]); % Sort by col1 desc, col2 desc
% 
%     % Select top k elements
%     rounded = zeros(size(w));
%     if k > 0
%         idx = sort_idx(1:k);
%         rounded(idx) = 1.0;
%     end
% end
