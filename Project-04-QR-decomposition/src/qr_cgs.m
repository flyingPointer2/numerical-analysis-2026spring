function [Q, R] = qr_cgs(A)
%QR_CGS Classical Gram-Schmidt QR factorization.
%
% For the j-th column, all projection coefficients are computed using the
% original column A(:,j). This is the classical Gram-Schmidt form.

    [m, n] = size(A);
    Q = zeros(m, n);
    R = zeros(n, n);

    for j = 1:n
        v = A(:, j);

        for i = 1:j-1
            R(i, j) = Q(:, i)' * A(:, j);
            v = v - R(i, j) * Q(:, i);
        end

        R(j, j) = norm(v, 2);
        if R(j, j) == 0
            error('Breakdown occurs in CGS: zero column encountered.');
        end
        Q(:, j) = v / R(j, j);
    end
end
