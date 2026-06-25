function [x, iter, flag, hist] = jacobi_solver_explicit(A, b, tol, maxit, x0, x_star)
%JACOBI_SOLVER_EXPLICIT Jacobi iteration implemented by explicit loops.
%
% Inputs:
%   A     : coefficient matrix
%   b     : right-hand side vector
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
    
    d = full(diag(A));
    if any(d == 0)
        error('Jacobi solver requires non-zero diagonal elements.');
    end

    flag = 0;
    hist.diff = [];
    hist.err = [];

    for iter = 1:maxit
        % % Update each component explicitly
        % for i = 1:n
        %     sigma = 0.0;
        %     for j = 1:n
        %         if j ~= i
        %             sigma = sigma + A(i,j) * x(j);
        %         end
        %     end
        %     x_new(i) = (b(i) - sigma) / A(i,i)
        % end
        Ax = A * x;                 
        x_new = (b - Ax + d .* x) ./ d;

        diff_inf = norm(x_new - x, inf);
        hist.diff(end+1,1) = diff_inf; 

        err_inf = norm(x_new - x_star, inf);
        hist.err(end+1,1) = err_inf; 

        if diff_inf < tol
            x = x_new;
            flag = 1;
            return;
        end

        % Divergence protection
        if any(~isfinite(x_new)) || norm(x_new, inf) > 1e100
            x = x_new;
            flag = 0;
            return;
        end

        x = x_new;
    end
end