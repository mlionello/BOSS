function T = calib_exhaustive(results_root, out_dir, opts)
% calibration of the npc test on the real nulls of the participants
% every shift is taken in turn as the real alignment of all of them
% fwer: share of shifts with a significant center
arguments
    results_root (1,1) string
    out_dir (1,1) string
    opts.seeds (1,:) string = ["A1", "TPOJ1", "amygdala", "a24"]
    opts.families (1,:) string = ["ac_loudness", "emo_rated"]
    opts.folder_pattern (1,1) string = "*__%s_fam2_WSCV_pca2sphere"
    opts.radius (1,1) double = 1
    opts.channel (1,1) string = "left"
    opts.null_subdir (1,1) string = "null_shape_validation"
    opts.n_boot (1,1) double = 10000
    opts.rng_seed (1,1) double = 0
end
    alphas = [0.05 0.01 0.001];
    if ~isfolder(out_dir)
        mkdir(out_dir);
    end
    rng(opts.rng_seed);
    T = table();
    for s = opts.seeds
        d = dir(fullfile(results_root, sprintf(opts.folder_pattern, s)));
        assert(numel(d) == 1, "expected one results folder for seed %s, found %d", s, numel(d));
        for f = opts.families
            nulls_dir = fullfile(d.folder, d.name, 'wscv', opts.null_subdir);
            L = load(fullfile(nulls_dir, sprintf("validate_null_shape_%s_rad%d_ch_%s.mat", f, opts.radius, opts.channel)), ...
                'all_null_raw', 'null_lags', 'null_min_shift', 'null_T');
            nsub = numel(L.all_null_raw); [n, nc] = size(L.all_null_raw{1});
            lags = double(L.null_lags(:)); ms = double(L.null_min_shift); Tn = double(L.null_T);
            assert(numel(lags) == n && issorted(lags) && all(diff(lags) == 1), 'retained rows must be consecutive lags');
            X = zeros(n, nc); below = zeros(n, numel(alphas));
            for i = 1:nsub
                U = rows_u(L.all_null_raw{i}, (1:n)', ms - 1);
                X = X - 2 * log(U);
                for a = 1:numel(alphas), below(:, a) = below(:, a) + sum(U < alphas(a), 2); end
            end
            L.all_null_raw = [];
            M = max(X, [], 2);
            sig = false(n, 3);
            for k = 1:n
                dd = abs(lags - lags(k)); keep = min(dd, Tn - dd) >= ms;
                r = npc_fwe_from_maxstat(X(k, :), M(keep));
                sig(k, :) = [any(r.fivecent), any(r.cent), any(r.mill)];
            end
            rate1 = below / (nsub * nc);
            fwer = mean(sig, 1); fl = mean(rate1, 1);
            % block bootstrap over the stand-in shifts
            nb = ceil(n / ms); bf = zeros(opts.n_boot, 3); bl = zeros(opts.n_boot, 3);
            for b = 1:opts.n_boot
                st = randi(n, nb, 1); idx = mod((st + (0:ms - 1))' - 1, n) + 1; idx = idx(1:n);
                bf(b, :) = mean(sig(idx, :), 1); bl(b, :) = mean(rate1(idx, :), 1);
            end
            ci_f = prctile(bf, [2.5 97.5]); ci_l = prctile(bl, [2.5 97.5]);
            row = table(s, f, nsub, nc, n, ms, round(n / ms), ...
                fwer(1), ci_f(1, 1), ci_f(2, 1), fwer(2), ci_f(1, 2), ci_f(2, 2), ...
                fl(1), ci_l(1, 1), ci_l(2, 1), fl(2), ci_l(1, 2), ci_l(2, 2), fl(3), ci_l(1, 3), ci_l(2, 3), ...
                'VariableNames', {'seed', 'family', 'n_subj', 'n_centres', 'n_shifts', 'min_shift', 'n_blocks', ...
                'fwer05', 'fwer05_lo', 'fwer05_hi', 'fwer01', 'fwer01_lo', 'fwer01_hi', ...
                'u05', 'u05_lo', 'u05_hi', 'u01', 'u01_lo', 'u01_hi', 'u001', 'u001_lo', 'u001_hi'});
            T = [T; row];
            save(fullfile(out_dir, "calib_" + s + "_" + f + ".mat"), 'sig', 'rate1', 'lags', 'ms', 'fwer', 'fl', 'ci_f', 'ci_l');
            fprintf('%s %s done\n', s, f);
            disp(row);
        end
    end
    writetable(T, fullfile(out_dir, 'calib_exhaustive_summary.csv'));
end

function u = rows_u(null_raw, rows, half_width)
% u-value of each row from a gaussian fit to the rows far enough from it
    a = atanh(min(max(null_raw, -1 + 1e-7), 1 - 1e-7));
    a = a - mean(a, 1);
    [n, m] = size(a);
    A = [zeros(1, m); cumsum(a, 1)];
    Q = [zeros(1, m); cumsum(a .^ 2, 1)];
    lo = max(rows - half_width, 1);
    hi = min(rows + half_width, n);
    nb_ref = n - (hi - lo + 1);
    mu = (A(n + 1, :) - (A(hi + 1, :) - A(lo, :))) ./ nb_ref;
    v = ((Q(n + 1, :) - (Q(hi + 1, :) - Q(lo, :))) - nb_ref .* mu .^ 2) ./ (nb_ref - 1);
    u = max(normcdf((a(rows, :) - mu) ./ sqrt(max(v, eps ^ 2))), realmin);
end
