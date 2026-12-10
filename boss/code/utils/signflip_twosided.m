function [t_obs, p_fwe, maxabs] = signflip_twosided(d, signs, opts)
% sign-flip test of the columns of d (rows are subjects), fwe from max |t|
% signs is [flips x subjects] of +-1
arguments
    d {mustBeNumeric}
    signs {mustBeNumeric}
    opts.max_block_elements (1,1) double = 2e7
end
    [n, nb_col] = size(d);
    nb_flips = size(signs, 1);
    assert(size(signs, 2) == n, "signs must be [nb_flips x %d].", n);

    t_obs = mean(d, 1) ./ (std(d, 0, 1) ./ sqrt(n));

    % t grows with a = signs*d/norm(d), only its max and min matter
    dn = d ./ sqrt(n * sum(d .^ 2, 1));
    signs = cast(signs, 'like', dn);
    block = max(1, floor(opts.max_block_elements / nb_col));
    amax = zeros(nb_flips, 1);
    amin = zeros(nb_flips, 1);
    for lo = 1:block:nb_flips
        rows = lo:min(lo + block - 1, nb_flips);
        a = signs(rows, :) * dn;
        amax(rows) = max(a, [], 2);
        amin(rows) = min(a, [], 2);
    end
    % |a| <= 1 up to rounding
    g = @(a) min(max(a, -1), 1) * sqrt(n - 1) ./ sqrt(1 - min(max(a, -1), 1) .^ 2);
    maxabs = max(g(amax), -g(amin));

    p_fwe = nan(1, nb_col);
    finite_cols = find(isfinite(t_obs));
    block = max(1, floor(opts.max_block_elements / nb_flips));
    for lo = 1:block:numel(finite_cols)
        cols = finite_cols(lo:min(lo + block - 1, numel(finite_cols)));
        p_fwe(cols) = (1 + sum(maxabs >= abs(t_obs(cols)), 1)) / (nb_flips + 1);
    end
end
