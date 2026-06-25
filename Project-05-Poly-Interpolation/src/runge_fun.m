function y = runge_fun(x)
%RUNGE_FUN Runge function R(x) = 1/(1+25x^2).

    y = 1 ./ (1 + 25 * x.^2);
end
