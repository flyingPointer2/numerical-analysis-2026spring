function [Q, R] = qr_householder(A)
%QR_HOUSEHOLDER Householder QR factorization.
%
% The returned Q is the economy-size Q, and R is n-by-n for A in R^{m-by-n}.

    [m, n] = size(A);
    Q_full = eye(m);
    R_full = A;

    for k = 1:min(m-1,n)
        x = R_full(k:m, k);
        norm_x = norm(x, 2);

        if norm_x == 0
            continue;
        end

        % Choose the sign to avoid cancellation.
        if x(1) >= 0
            alpha = -norm_x;
        else
            alpha = norm_x;
        end

        v = x;
        v(1) = v(1) - alpha;
        v = v / norm(v, 2);

        R_full(k:m, k:n) = R_full(k:m, k:n) - 2 * v * (v' * R_full(k:m, k:n));
        Q_full(:, k:m) = Q_full(:, k:m) - 2 * (Q_full(:, k:m) * v) * v';
    end

    Q = Q_full(:, 1:n);
    R = R_full(1:n, :);
end
