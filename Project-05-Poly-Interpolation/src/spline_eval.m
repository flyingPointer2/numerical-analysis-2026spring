function sval = spline_eval(xnode, yval, M, xeval)
%SPLINE_EVAL Evaluate cubic spline using the second-derivative formula.

    xnode = xnode(:);
    yval = yval(:);
    M = M(:);
    xeval_size = size(xeval);
    xeval = xeval(:);

    n = length(xnode) - 1;
    sval = zeros(size(xeval));

    for i = 1:n
        % Select the data loacted at [x_i, x_{i+1}) or [x_i, x_{i+1}]
        if i < n
            idx = (xeval >= xnode(i)) & (xeval < xnode(i+1));
        else
            idx = (xeval >= xnode(i)) & (xeval <= xnode(i+1));
        end

        h = xnode(i+1) - xnode(i);
        x = xeval(idx);

        sval(idx) = M(i)   * (xnode(i+1) - x).^3 / (6*h) + ...
                    M(i+1) * (x - xnode(i)).^3   / (6*h) + ...
                    (yval(i)   - M(i)   * h^2 / 6) * (xnode(i+1) - x) / h + ...
                    (yval(i+1) - M(i+1) * h^2 / 6) * (x - xnode(i))   / h;
    end

    sval = reshape(sval, xeval_size);
end
