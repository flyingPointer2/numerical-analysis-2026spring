function y = piecewise_fun(x)
%PIECEWISE_FUN Piecewise function in the interpolation experiment.

    y = zeros(size(x));

    idx1 = (x >= -1) & (x < 0);
    idx2 = (x >= 0) & (x < 0.5);
    idx3 = (x >= 0.5) & (x <= 1);

    y(idx1) = sin(pi * x(idx1));
    y(idx2) = cos(pi * x(idx2));
    y(idx3) = 0;
end
