function edges_effR = calc_effR(num_nodes, edge_list, pivot)
    % L_x: full Laplacian (n x n)
    % edge_list: [m x 2] candidate edges (node indices 1..n)
    % pivot: node index to ground (1..n)
    %
    % Returns:
    %   f     = logdet of grounded Laplacian
    %   grad  = d/dw logdet, size m x 1
    L_x = laplacian_w(num_nodes, edge_list, edge_list(:,3));

    n = size(L_x,1);    

    % Remove pivot row/col
    keep_idx = [1:pivot-1, pivot+1:n];
    Lg = L_x(keep_idx, keep_idx);

    % Factor with AMD permutation
    p = amd(Lg);
    try
        R = chol(Lg(p,p),'upper');
    catch
        R = chol(Lg(p,p)+speye(n)*1e-6, 'upper');
    end

    % Logdet
    f = full(2*sum(log(diag(R))));

    % Build incidence matrix (n-1 x m)
    m = size(edge_list,1);
    D = zeros(n-1,m);
    for e = 1:m
        i = edge_list(e,1);
        j = edge_list(e,2);

        if i ~= pivot
            row = i;
            if i > pivot, row = row-1; end   % shift down if after pivot
            D(row,e) =  1;
        end
        if j ~= pivot
            row = j;
            if j > pivot, row = row-1; end
            D(row,e) = -1;
        end

    end

    % Solve Lg^{-1} D  (multi-RHS)
    rhs = D(p,:);
    Y = R \ (R' \ rhs);     
    X = zeros(n-1,m);
    X(p,:) = Y;

    % Effective resistances for each edge
    edges_effR = edge_list;
    edges_effR(:,3) = sum(D .* X, 1)';   % each col: d_e' * Lg^{-1} d_e

end
