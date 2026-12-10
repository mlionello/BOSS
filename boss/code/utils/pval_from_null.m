function [z, pval, null_mean, null_sd] = pval_from_null(real_val, null_draws, opts)
% u-value from a gaussian fit to null_draws, on the atanh scale if asked
% z is positive when the feature explains more than chance
% real_val is [k x centers], null_draws [draws x centers]
arguments
    real_val (:,:) double
    null_draws (:,:) double
    opts.transform (1,1) string {mustBeMember(opts.transform, ["atanh", "none"])} = "atanh"
end

    if opts.transform == "atanh"
        % atanh needs values strictly inside (-1, 1)
        clip = @(x) min(max(x, -1 + 1e-7), 1 - 1e-7);
        real_val = atanh(clip(real_val));
        null_draws = atanh(clip(null_draws));
    end

    null_mean = mean(null_draws, 1);
    null_sd = max(std(null_draws, 0, 1), eps);
    z = -(real_val - null_mean) ./ null_sd;
    % realmin keeps -2*log(pval) finite in the Fisher combination
    pval = max(normcdf(-z), realmin);
end
