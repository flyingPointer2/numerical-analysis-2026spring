function M = spline_M_clamped(xnode, yval, fp_left, fp_right)
%SPLINE_M_CLAMPED Solve second derivatives for clamped cubic spline.
%
% Clamped boundary conditions:
%   S'(x0) = fp_left, S'(xn) = fp_right.

    xnode = xnode(:);
    yval = yval(:);
    n = length(xnode) - 1;
    h = diff(xnode);

    A = zeros(n+1, n+1);
    rhs = zeros(n+1, 1);

    A(1, 1) = 2 * h(1);
    A(1, 2) = h(1);
    rhs(1) = 6 * ((yval(2) - yval(1)) / h(1) - fp_left);

    for i = 2:n
        A(i, i-1) = h(i-1);
        A(i, i)   = 2 * (h(i-1) + h(i));
        A(i, i+1) = h(i);
        rhs(i) = 6 * ((yval(i+1) - yval(i)) / h(i) - ...
                      (yval(i) - yval(i-1)) / h(i-1));
    end

    A(n+1, n) = h(n);
    A(n+1, n+1) = 2 * h(n);
    rhs(n+1) = 6 * (fp_right - (yval(n+1) - yval(n)) / h(n));

    M = A \ rhs;
end
