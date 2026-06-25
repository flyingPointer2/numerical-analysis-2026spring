function [A, b, u_star, X, Y] = poisson_system_2d(N)
%POISSON_SYSTEM_2D Assemble the linear system from the five-point stencil.
%
% The equation is
%   -(u_xx + u_yy) = 2*pi^2*sin(pi*x)*sin(pi*y)
% on (0,1)x(0,1), with homogeneous Dirichlet boundary conditions.

    h = 1 / (N + 1);

    e = ones(N,1);
    T = spdiags([-e, 4*e, -e], -1:1, N, N);
    I = speye(N);
    S = spdiags([e, e], [-1, 1], N, N);

    % Block tridiagonal matrix
    A = kron(speye(N), T) + kron(S, -I);

    x = (1:N)' * h;
    y = (1:N)' * h;
    [X, Y] = meshgrid(x, y);

    U = sin(pi*X) .* sin(pi*Y);
    F = 2*pi^2 * U;

    u_star = U(:);
    b = h^2 * F(:);
end