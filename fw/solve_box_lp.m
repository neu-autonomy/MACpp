function solution = solve_box_lp(g)
    % Maximize the objective function
    %     g^T x
    % subject to
    %     0 <= x <= 1
    % 
    % The closed-form solution to this problem is given by a vector with 1's in
    % the positions of all nonnegative elements of g.

    solution = zeros(g);
    solution(g > 0.0) = 1.0;
end