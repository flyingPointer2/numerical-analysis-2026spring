function pval = piecewise_linear_eval(xnode, yval, xeval)
%PIECEWISE_LINEAR_EVAL Evaluate piecewise linear interpolation function.

    xnode = xnode(:);
    yval = yval(:);
    xeval_size = size(xeval);
    xeval = xeval(:);

    n = length(xnode) - 1;
    pval = zeros(size(xeval));

    for i = 1:n
        % Select the data loacted at [x_i, x_{i+1}) or [x_i, x_{i+1}]
        if i < n
            idx = (xeval >= xnode(i)) & (xeval < xnode(i+1));
        else
            idx = (xeval >= xnode(i)) & (xeval <= xnode(i+1));
        end

        h = xnode(i+1) - xnode(i);
        pval(idx) = yval(i)   * (xnode(i+1) - xeval(idx)) / h + ...
                    yval(i+1) * (xeval(idx) - xnode(i))   / h;
    end

    pval = reshape(pval, xeval_size);
end
