function [x, iter, flag, hist] = pcg_solver_custom(A, b, tol, maxit, x0, Msolve)
%PCG_SOLVER_CUSTOM Preconditioned conjugate gradient method.
%
% Inputs:
%   Msolve : function handle that applies M^{-1}

    x = x0;
    r = b - A*x;
    z = Msolve(r);  % Precondition
    p = z;
    rz_old = r' * z;

    hist.diff = [];
    flag = 0;

    for iter = 1:maxit
        Ap = A * p;
        alpha = rz_old / (p' * Ap);

        x_new = x + alpha * p;
        diff_inf = norm(x_new - x, inf);
        hist.diff(end+1,1) = diff_inf; 

        if diff_inf < tol
            x = x_new;
            flag = 1;
            return;
        end

        r = r - alpha * Ap;
        z = Msolve(r);
        rz_new = r' * z;
        beta = rz_new / rz_old;
        p = z + beta * p;

        x = x_new;
        rz_old = rz_new;
    end
end