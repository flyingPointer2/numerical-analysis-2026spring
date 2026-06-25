function err_inf = interpolation_error_metrics(ftrue, fapprox)
%INTERPOLATION_ERROR_METRICS Compute infinity-norm interpolation error.

    err_inf = max(abs(ftrue(:) - fapprox(:)));
end
