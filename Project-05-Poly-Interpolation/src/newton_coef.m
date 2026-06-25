function a = newton_coef(xnode, yval)
%NEWTON_COEF Compute Newton divided-difference coefficients.
%
% The output a satisfies
%   p(x) = a(1) + a(2)(x-x0) + ... + a(n+1)(x-x0)...(x-xn-1).

    xnode = xnode(:);
    a = yval(:);            % a_i = f[x_i] = f(x_i)
    n = length(xnode) - 1;

    for k = 1:n
        % Now: a_i = f[x_{i-k+1},\cdots,x_i]
        for i = n+1:-1:k+1
            a(i) = (a(i) - a(i-1)) / (xnode(i) - xnode(i-k));
        end
        % Now: a_i = f[x_{i-k},x_{i-k+1},\cdots,x_i]
    end
end
