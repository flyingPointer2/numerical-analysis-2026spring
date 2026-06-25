function [x, iter, flag, hist] = cg_solver(A, b, tol, maxit, x0)
%CG_SOLVER Classical conjugate gradient method for solving Ax=b
%
% Stopping criterion:
%   ||x^(k+1) - x^(k)||_inf < tol,  or iteration count > maxit

    x = x0;
    r = b - A*x;
    p = r;

    hist.diff = [];
    flag = 0;

    for iter = 1:maxit
        Ap = A * p;
        alpha = (r' * r) / (p' * Ap);

        x_new = x + alpha * p;
        diff_inf = norm(x_new - x, inf);
        hist.diff(end+1,1) = diff_inf;

        if diff_inf < tol
            x = x_new;
            flag = 1;
            return;
        end

        r_new = r - alpha * Ap;
        beta = (r_new' * r_new) / (r' * r);
        p = r_new + beta * p;

        x = x_new;
        r = r_new;
    end
end