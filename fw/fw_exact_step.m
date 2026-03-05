function [gamma, L, info] = fw_exact_step(problem, x, gradf, d, L, f_tm1, f_t, k)
    function f = objective(gamma)
        [f, ~] = problem(x+d*gamma);
    end
    [gamma, ~, ~, info] = fminbnd(@objective, 0,1);
end