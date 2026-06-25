function [orth_err, fact_err, lower_err] = qr_error_metrics(A, Q, R)
%QR_ERROR_METRICS Compute error indicators for QR factorization.
%
% orth_err : ||Q^T Q - I||_F
% fact_err : ||A - QR||_F / ||A||_F
% lower_err: ||tril(R,-1)||_F

    n = size(Q, 2);

    orth_err = norm(Q' * Q - eye(n), 'fro');
    fact_err = norm(A - Q * R, 'fro') / norm(A, 'fro');
    lower_err = norm(tril(R, -1), 'fro');
end
