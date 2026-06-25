function xnode = chebyshev_nodes(N)
%CHEBYSHEV_NODES Generate Chebyshev-type nodes on [-1, 1].

    i = (0:N).';
    xnode = cos((2*i + 1) * pi / (2*N + 2));

    % Sort nodes increasingly for plotting consistency.
    xnode = sort(xnode);
end
