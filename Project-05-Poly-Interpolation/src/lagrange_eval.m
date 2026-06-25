function pval = lagrange_eval(xnode, yval, xeval)
%LAGRANGE_EVAL Evaluate Lagrange interpolation polynomial by product formula.
%
% This function uses the direct formula
%   L_n(x) = sum_k y_k prod_{i ~= k} (x - x_i)/(x_k - x_i).

    xnode = xnode(:);
    yval = yval(:);
    xeval_size = size(xeval);
    xeval = xeval(:);

    n = length(xnode) - 1;
    pval = zeros(size(xeval));

    for k = 1:n+1
        lk = ones(size(xeval));
        for i = 1:n+1
            if i ~= k
                lk = lk .* (xeval - xnode(i)) / (xnode(k) - xnode(i));
            end
        end
        pval = pval + yval(k) * lk;
    end

    pval = reshape(pval, xeval_size);
end
