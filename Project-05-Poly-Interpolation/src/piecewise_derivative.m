function y = piecewise_derivative(x)
%PIECEWISE_DERIVATIVE Derivative on the smooth pieces of the piecewise function.

    y = zeros(size(x));

    idx1 = (x >= -1) & (x < 0);
    idx2 = (x >= 0) & (x < 0.5);
    idx3 = (x >= 0.5) & (x <= 1);

    y(idx1) = pi * cos(pi * x(idx1));
    y(idx2) = -pi * sin(pi * x(idx2));
    y(idx3) = 0;
end
