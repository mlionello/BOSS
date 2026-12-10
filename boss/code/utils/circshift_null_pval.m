function stats = circshift_null_pval(ctx, feat, opts)
% residual correlation against circular shifts of the feature, all lags at once
% opts.draw_shifts: lags used as null draws for the group combination
arguments
    ctx (1,1) struct
    feat (:,:) single
    opts.n_shifts (1,1) double = 10000
    opts.min_shift (1,1) double {mustBePositive} = 100
    opts.exact (1,1) logical = true
    opts.report_parametric_z (1,1) logical = true
    opts.verify_n_checks (1,1) double = 5
    opts.max_batch_bytes (1,1) double = 1e9
    opts.retain_full_null (1,1) logical = false
    opts.draw_shifts (1,:) double = []
    opts.return_draw_z (1,1) logical = false
    opts.draw_std_loc (:,1) double = []
    opts.draw_std_scale (:,1) double = []
end

    T = ctx.T;
    assert(size(feat, 1) == T, "feat must have the same number of timepoints as the context (T=%d).", T);
    assert(2 * opts.min_shift < T, ...
        "opts.min_shift (%d) leaves no valid shift range for a series of length %d.", opts.min_shift, T);
    nb_centers_total = ctx.nb_centers;
    k = size(feat, 2);
    if ~isempty(opts.draw_shifts)
        assert(opts.report_parametric_z, "opts.draw_shifts needs opts.report_parametric_z (its terms are parametric u-values).");
        assert(all(opts.draw_shifts >= opts.min_shift & opts.draw_shifts <= T - opts.min_shift), ...
            "opts.draw_shifts must lie within [min_shift, T - min_shift].");
        assert(opts.exact, "opts.draw_shifts needs opts.exact (the real value's fit must use the whole valid window, as each draw's does).");
        fisher_terms = zeros(numel(opts.draw_shifts), nb_centers_total, 'single');
    end
    has_std = ~isempty(opts.draw_std_loc) || ~isempty(opts.draw_std_scale);
    if opts.return_draw_z || has_std
        assert(~isempty(opts.draw_shifts), "opts.return_draw_z and opts.draw_std_loc/_scale need opts.draw_shifts.");
    end
    if opts.return_draw_z
        draw_z = zeros(numel(opts.draw_shifts), nb_centers_total, 'single');
    end
    if has_std
        assert(numel(opts.draw_std_loc) == numel(opts.draw_shifts) && numel(opts.draw_std_scale) == numel(opts.draw_shifts), ...
            "opts.draw_std_loc and opts.draw_std_scale need one value per draw.");
        assert(all(opts.draw_std_scale > 0), "opts.draw_std_scale must be positive.");
        fisher_terms_std = zeros(numel(opts.draw_shifts), nb_centers_total, 'single');
    end

    % whitened feature
    Fc = double(feat) - mean(double(feat), 1);
    [R, not_pd] = chol(Fc' * Fc);
    assert(not_pd == 0, "feat is rank-deficient after demeaning -- cannot residualize on it.");
    Fw = Fc / R;
    Fw_hat = conj(fft(Fw, [], 1));

    % valid shifts are min_shift .. T - min_shift
    row_lo = opts.min_shift + 1;
    row_hi = T - opts.min_shift + 1;
    nb_valid_lags = row_hi - row_lo + 1;

    if opts.retain_full_null
        assert(nb_centers_total <= 2000, ["opts.retain_full_null is for small diagnostic samples (<=2000 centers) only -- " ...
             "a %d-center call would allocate a %dx%d null matrix. Use chunked production calls " ...
             "without this flag for whole-brain work."], nb_centers_total, nb_valid_lags, nb_centers_total);
        corr_null_full = nan(nb_valid_lags, nb_centers_total);
    end

    if opts.exact
        nb_null_rows = nb_valid_lags;
    else
        nb_null_rows = opts.n_shifts;
    end
    nb_draw_arrays = 2 + 2 * (opts.return_draw_z || has_std);
    % centers are processed in batches that fit in max_batch_bytes
    bytes_per_center = 8 * (13 * T + 2 * nb_null_rows + nb_draw_arrays * numel(opts.draw_shifts));
    batch_size = max(1, min(nb_centers_total, floor(opts.max_batch_bytes / bytes_per_center)));
    nb_batches = ceil(nb_centers_total / batch_size);

    corr_res_real = nan(1, nb_centers_total);
    pval = nan(1, nb_centers_total);
    z = nan(1, nb_centers_total);
    nb_used = nan;
    if opts.report_parametric_z
        null_mean = nan(1, nb_centers_total);
        null_sd = nan(1, nb_centers_total);
        z_parametric = nan(1, nb_centers_total);
        pval_parametric = nan(1, nb_centers_total);
    end

    % mean2mean: one seed series for every center
    shared_source = isfield(ctx, 'shared_source') && ctx.shared_source;
    if shared_source
        MwU1 = ifft(Fw_hat .* ctx.Uhat, [], 1, 'symmetric');
        resUU1 = max(ctx.UcUc - sum(MwU1 .^ 2, 2), eps);
    end

    % the first batch checks the fft shortcut against the direct computation
    verified = false;
    cr = "";
    co = onCleanup(@() fprintf('\n'));
    init_time = tic;
    last_toc = toc(init_time);

    for bi = 1:nb_batches
        lo = (bi - 1) * batch_size + 1;
        hi = min(bi * batch_size, nb_centers_total);
        idx = lo:hi;
        nb = numel(idx);

        if toc(init_time) > last_toc + 1
            msg = compose("batch %d/%d (centers %d-%d)", bi, nb_batches, lo, hi);
            fprintf(cr + msg);
            cr = repmat('\b', 1, strlength(msg));
            last_toc = toc(init_time);
        end

        if ~verified
            nb_checks = min(opts.verify_n_checks, T - 2 * opts.min_shift + 1);
            check_shifts = randi([opts.min_shift, T - opts.min_shift], 1, nb_checks);
            check_U = zeros(k, nb, nb_checks);
            check_V = zeros(k, nb, nb_checks);
        end

        % cross correlations of the series with the whitened feature at every lag
        Vhat_b = ctx.Vhat(:, idx);
        Q_VV = zeros(T, nb);
        Q_UV = zeros(T, nb);
        if shared_source
            for a = 1:k
                MV = ifft(Fw_hat(:, a) .* Vhat_b, [], 1, 'symmetric');
                Q_VV = Q_VV + MV .^ 2;
                Q_UV = Q_UV + MwU1(:, a) .* MV;
                if ~verified
                    check_V(a, :, :) = reshape(MV(check_shifts + 1, :)', 1, nb, nb_checks);
                end
            end
            clear MV Vhat_b
            resUU = resUU1;
        else
            Uhat_b = ctx.Uhat(:, idx);
            Q_UU = zeros(T, nb);
            for a = 1:k
                MU = ifft(Fw_hat(:, a) .* Uhat_b, [], 1, 'symmetric');
                MV = ifft(Fw_hat(:, a) .* Vhat_b, [], 1, 'symmetric');
                Q_UU = Q_UU + MU .^ 2;
                Q_VV = Q_VV + MV .^ 2;
                Q_UV = Q_UV + MU .* MV;
                if ~verified
                    check_U(a, :, :) = reshape(MU(check_shifts + 1, :)', 1, nb, nb_checks);
                    check_V(a, :, :) = reshape(MV(check_shifts + 1, :)', 1, nb, nb_checks);
                end
            end
            clear MU MV Uhat_b Vhat_b
            resUU = max(ctx.UcUc(idx) - Q_UU, eps);
            clear Q_UU
        end

        if ~verified
            for j = 1:nb_checks
                sc = check_shifts(j);
                Fw_shift = circshift(Fw, sc, 1);
                if shared_source
                    check_fft_lag(Fw_shift' * ctx.Uc, MwU1(sc + 1, :)', sc);
                else
                    check_fft_lag(Fw_shift' * ctx.Uc(:, idx), check_U(:, :, j), sc);
                end
                check_fft_lag(Fw_shift' * ctx.Vc(:, idx), check_V(:, :, j), sc);
            end
            clear check_U check_V
            verified = true;
        end

        % residual correlation at every lag, row 1 is the real alignment
        resVV = max(ctx.VcVc(idx) - Q_VV, eps);
        clear Q_VV
        corr_null_all = (ctx.UcVc(idx) - Q_UV) ./ sqrt(resUU .* resVV);
        clear Q_UV resUU resVV

        corr_res_real(idx) = corr_null_all(1, :);

        if opts.exact
            corr_null_valid = corr_null_all(row_lo:row_hi, :);
        else
            valid_rows = row_lo:row_hi;
            sel = valid_rows(randi(numel(valid_rows), 1, opts.n_shifts));
            corr_null_valid = corr_null_all(sel, :);
        end
        nb_used = size(corr_null_valid, 1);

        % rank p-value of the real alignment among the valid shifts
        nb_leq = sum(corr_null_valid <= corr_res_real(idx), 1);
        pval(idx) = (1 + nb_leq) / (nb_used + 1);
        pval_safe = min(pval(idx), 1 - 1 / (nb_used + 1));
        z(idx) = -norminv(pval_safe);

        if opts.report_parametric_z
            [z_parametric(idx), pval_parametric(idx), null_mean(idx), null_sd(idx)] = ...
                pval_from_null(corr_res_real(idx), corr_null_valid);
            if ~isempty(opts.draw_shifts)
                z_draws = equivariant_z(corr_null_all, opts.draw_shifts, opts.min_shift);
                fisher_terms(:, idx) = single(-2 * log(max(normcdf(-z_draws), realmin)));
                if opts.return_draw_z
                    draw_z(:, idx) = single(z_draws);
                end
                if has_std
                    z_std = (z_draws - opts.draw_std_loc) ./ opts.draw_std_scale;
                    fisher_terms_std(:, idx) = single(-2 * log(max(normcdf(-z_std), realmin)));
                    clear z_std
                end
                clear z_draws
            end
        end
        if opts.retain_full_null
            corr_null_full(:, idx) = corr_null_valid;
        end
        clear corr_null_all corr_null_valid
    end

    stats = struct();
    stats.corr_full = ctx.corr_full;
    stats.corr_res_real = corr_res_real;
    stats.pval = pval;
    stats.z = z;
    stats.n_shifts = nb_used;
    stats.min_shift = opts.min_shift;
    stats.exact = opts.exact;
    if opts.report_parametric_z
        stats.null_mean = null_mean;
        stats.null_sd = null_sd;
        stats.z_parametric = z_parametric;
        stats.pval_parametric = pval_parametric;
    end
    if opts.retain_full_null
        stats.corr_null_full = corr_null_full;
    end
    if ~isempty(opts.draw_shifts)
        stats.fisher_terms = fisher_terms;
    end
    if opts.return_draw_z
        stats.draw_z = draw_z;
    end
    if has_std
        stats.fisher_terms_std = fisher_terms_std;
    end
end

function z = equivariant_z(corr_all, shifts, min_shift)
% z of each draw against the lags far enough from it, atanh scale
    T = size(corr_all, 1);
    a = atanh(min(max(corr_all, -1 + 1e-7), 1 - 1e-7));
    a = a - mean(a, 1);
    nb_ref = T - (2 * min_shift - 1);
    A = cumsum(a, 1);
    Q = cumsum(a .^ 2, 1);
    lo = shifts(:) - min_shift + 1;
    hi = shifts(:) + min_shift - 1;
    mu = (A(T, :) - (A(hi + 1, :) - A(lo, :))) / nb_ref;
    v = ((Q(T, :) - (Q(hi + 1, :) - Q(lo, :))) - nb_ref * mu .^ 2) / (nb_ref - 1);
    clear A Q
    z = -((a(shifts + 1, :) - mu) ./ sqrt(max(v, eps ^ 2)));
end

function check_fft_lag(M_direct, M_fft, sc)
% the fft cross correlation must match the direct one at that shift
    scale = max(1, max(abs(M_direct(:))));
    d = max(abs(M_direct(:) - M_fft(:)));
    assert(d < 1e-3 * scale, ["FFT circular cross-correlation shortcut disagrees with the direct " ...
         "computation at shift %d (max abs diff %.3g, scale %.3g) -- lag/sign " ...
         "convention bug, do not trust results."], sc, d, scale);
end
