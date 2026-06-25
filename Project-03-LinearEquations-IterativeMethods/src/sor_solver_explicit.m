function [x, iter, flag, hist] = sor_solver_explicit(A, b, omega, tol, maxit, x0, x_star)
%SOR_SOLVER_EXPLICIT SOR iteration implemented by explicit loops.
%
% Inputs:
%   A     : coefficient matrix
%   b     : right-hand side vector
%   omega : relaxation parameter
%   tol   : stopping tolerance for ||x^(k+1)-x^(k)||_inf
%   maxit : maximum number of iterations
%   x0    : initial guess
%   x_star: exact solution
%
% Outputs:
%   x     : computed solution
%   iter  : number of iterations performed
%   flag  : 1 if converged, 0 otherwise
%   hist  : history of iteration differences

    n = length(b);
    x = x0;

    flag = 0;
    hist.diff = [];
    hist.err = [];

    for iter = 1:maxit
        x_old = x;

        for i = 1:n
            sigma1 = A(i, 1:i-1) * x(1:i-1);       % newest values
            sigma2 = A(i, i+1:n) * x_old(i+1:n);   % previous values
            x(i) = (1 - omega) * x_old(i) + omega * (b(i) - sigma1 - sigma2) / A(i,i);
        end

        diff_inf = norm(x - x_old, inf);
        hist.diff(end+1,1) = diff_inf; 

        err_inf = norm(x - x_star, inf);
        hist.err(end+1,1) = err_inf; 

        if diff_inf < tol
            flag = 1;
            return;
        end

        % Divergence protection
        if any(~isfinite(x)) || norm(x, inf) > 1e100
            flag = 0;
            return;
        end
    end
end