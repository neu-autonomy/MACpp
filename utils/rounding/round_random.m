
function x = round_random(w, k)
    % Bernoulli rounding: expected number of selections = k
    %
    % w: relaxed solution in [0,1]^m
    % k: expected number of selected edges

    m = length(w);
    x = zeros(m,1);
    r = rand(m,1);
    x(w > r) = 1.0;
end
% 
% function rounded = round_random(w, k)
% % ROUND_RANDOM Round a relaxed solution to binary solution using random sampling
% %
% % Inputs:
% %   w: A solution in the feasible set for the relaxed problem
% %   k: The number of edges to select
% %
% % Output:
% %   rounded: A solution in the feasible set for the original problem
% 
%     rounded = zeros(size(w));
%     if k > 0
%         % Normalize w to get probabilities
%         probabilities = w / sum(w);
% 
%         % Sample k edges without replacement
%         edges = 1:length(w);
%         selected_edges = randsample(edges, k, true, probabilities);
% 
%         % Set selected edges to 1
%         rounded(selected_edges) = 1.0;
%     end
% end