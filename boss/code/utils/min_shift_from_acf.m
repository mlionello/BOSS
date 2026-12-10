function min_shift = min_shift_from_acf(x, threshold, floor_val)
% first lag >= floor_val where the autocorrelation of x drops below threshold
% (half the series if it never does)
    x = double(x(:));
    x = x - mean(x);
    n = numel(x);
    c0 = sum(x.^2);
    max_lag = floor(n / 2) - 1;
    for lag = floor_val:max_lag
        ac = sum(x(1:end-lag) .* x(1+lag:end)) / c0;
        if abs(ac) < threshold
            min_shift = lag;
            return
        end
    end
    min_shift = max_lag;
end
