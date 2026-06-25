function A = build_test_matrix(eps_val)
%BUILD_TEST_MATRIX Construct the test matrix for the QR experiment.

    A = zeros(5, 4);
    A(1, :) = 1;
    for j = 1:4
        A(j+1, j) = eps_val;
    end
end
