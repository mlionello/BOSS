function z = equivariant_lag_z(a, shifts, min_shift)
% z of a [T x n] at the given lags, each standardized with the lags
% far enough from it (min_shift), as for the draws of circshift_null_pval
arguments
    a (:,:) double
    shifts (:,1) double
    min_shift (1,1) double {mustBePositive, mustBeInteger}
end
    T = size(a, 1);
    if any(shifts < min_shift | shifts > T - min_shift | shifts ~= round(shifts))
        error("shifts must be integer lags within [min_shift, T - min_shift] = [%d, %d].", ...
            min_shift, T - min_shift);
    end
    a = a - mean(a, 1);  % z is not affected, the sums are better conditioned
    nb_ref = T - (2 * min_shift - 1);
    A = cumsum(a, 1);
    Q = cumsum(a .^ 2, 1);
    lo = shifts - min_shift + 1;  % excluded lags lo..hi
    hi = shifts + min_shift - 1;
    mu = (A(T, :) - (A(hi + 1, :) - A(lo, :))) / nb_ref;
    v = ((Q(T, :) - (Q(hi + 1, :) - Q(lo, :))) - nb_ref * mu .^ 2) / (nb_ref - 1);
    z = (a(shifts + 1, :) - mu) ./ sqrt(max(v, eps ^ 2));
end
