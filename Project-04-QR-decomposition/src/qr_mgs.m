function [Q, R] = qr_mgs(A)
%QR_MGS Modified Gram-Schmidt QR factorization.
%
% The remaining columns are updated immediately after each projection, which
% usually gives better numerical orthogonality than CGS.

    [m, n] = size(A);
    Q = zeros(m, n);
    R = zeros(n, n);
    V = A;

    for i = 1:n
        R(i, i) = norm(V(:, i), 2);
        if R(i, i) == 0
            error('Breakdown occurs in MGS: zero column encountered.');
        end
        Q(:, i) = V(:, i) / R(i, i);

        for j = i+1:n
            R(i, j) = Q(:, i)' * V(:, j);
            V(:, j) = V(:, j) - R(i, j) * Q(:, i);
        end
    end
end
