function solution = solve_subset_box_lp(g,k)
    % Returns max g'x s.t. 0 < x < 1, 1'x = k
    solution = round_nearest(g,k);
end