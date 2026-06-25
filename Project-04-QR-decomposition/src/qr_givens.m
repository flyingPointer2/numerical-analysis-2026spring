function [Q, R] = qr_givens(A)
%QR_GIVENS Givens QR factorization.
%
% The returned Q is the economy-size Q, and R is n-by-n for A in R^{m-by-n}.

    [m, n] = size(A);
    Q_full = eye(m);
    R_full = A;

    for j = 1:n
        for i = m:-1:(j+1)
            a = R_full(i-1, j);
            b = R_full(i, j);

            if b == 0
                continue;
            end

            r = hypot(a, b);
            c = a / r;
            s = b / r;

            G = [c, s; -s, c];
            idx = [i-1, i];

            R_full(idx, :) = G * R_full(idx, :);
            Q_full(:, idx) = Q_full(:, idx) * G';
        end
    end

    Q = Q_full(:, 1:n);
    R = R_full(1:n, :);
end
