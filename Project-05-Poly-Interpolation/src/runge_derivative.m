function y = runge_derivative(x)
%RUNGE_DERIVATIVE Derivative of the Runge function.

    y = -50 * x ./ (1 + 25 * x.^2).^2;
end
