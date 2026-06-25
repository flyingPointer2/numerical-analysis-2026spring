function M = spline_M_natural(xnode, yval)
%SPLINE_M_NATURAL Solve second derivatives for natural cubic spline.
%
% Natural boundary conditions:
%   S''(x0) = 0, S''(xn) = 0.

    xnode = xnode(:);
    yval = yval(:);
    n = length(xnode) - 1;
    h = diff(xnode);

    A = zeros(n+1, n+1);
    rhs = zeros(n+1, 1);

    A(1, 1) = 1;
    A(n+1, n+1) = 1;

    for i = 2:n
        A(i, i-1) = h(i-1);
        A(i, i)   = 2 * (h(i-1) + h(i));
        A(i, i+1) = h(i);
        rhs(i) = 6 * ((yval(i+1) - yval(i)) / h(i) - ...
                      (yval(i) - yval(i-1)) / h(i-1));
    end

    M = A \ rhs;
end
