


function x_best = round_madow(w, k, seed, value_fn, max_iters)
    % Wrapper for Madow rounding, with optional multi-start to maximize value_fn
    if nargin < 3, seed = []; end
    if nargin < 4, value_fn = []; end
    if nargin < 5, max_iters = 1; end

    if isempty(value_fn) || max_iters == 1
        x_best = round_madow_base(w, k, seed);
        return
    end

    best_val = -inf;
    x_best = [];
    for it = 1:max_iters
        x = round_madow_base(w, k, seed);
        val = value_fn(x);
        if val > best_val
            best_val = val;
            x_best = x;
        end
    end
end


function x = round_madow_base(w, k, seed)
    % Madow rounding implementation
    m = length(w);

    if isempty(seed)
        u = rand();
    else
        rng(seed);
        u = rand();
    end

    x = zeros(m,1);
    sumw = cumsum(w(:));
    pi = [0; sumw(1:end-1)];
    
    for i = 0:(k-1)
        total = u + i;
        idx = find((pi <= total) & (total < sumw));
        x(idx) = 1.0;
    end

    assert(sum(x) == k, sprintf('Error: %.0f != %d', sum(x), k));
end