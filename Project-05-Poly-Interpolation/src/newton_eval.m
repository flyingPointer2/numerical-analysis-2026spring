function pval = newton_eval(a, xnode, xeval)
%NEWTON_EVAL Evaluate Newton interpolation polynomial by nested multiplication.

    a = a(:);
    xnode = xnode(:);
    xeval_size = size(xeval);
    xeval = xeval(:);

    n = length(a) - 1;
    pval = a(n+1) * ones(size(xeval));

    for k = n:-1:1
        pval = a(k) + (xeval - xnode(k)) .* pval;
    end
    % The above is mathematically equal to: 
    %       N_N(x)=\sum_{k=0}^{N}a_k\omega_k(x)

    pval = reshape(pval, xeval_size);
end
