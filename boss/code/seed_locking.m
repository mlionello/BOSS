function summary = seed_locking(folder, opts)
% does a family account for the seed's own signal at the real alignment?
% Pillai trace of the seed signal and the family at every circular lag, rank p and
% z per subject, group test of the mean z against the same shifts of all subjects
arguments
    folder (1,1) string
    opts.families (1,:) string = strings(1, 0)
    opts.channels (1,:) string {mustBeMember(opts.channels, ["left", "right"])} = ["left", "right"]
    opts.radius (1,1) double = 1
    opts.seed_dir (1,1) string = ""
    opts.common_mask_file (1,1) string = ""
    opts.run_lengths (1,:) double = [2515 2515]
    opts.alpha (1,1) double = 0.05
    opts.link_maps (1,1) logical = true
    opts.link_shares (1,1) logical = true
    opts.link_deviates (1,1) logical = true
    opts.qc_dir (1,1) string = ""
    opts.qc_criterion (1,1) string = "fdr0.05"
    opts.design_dir (1,1) string = ""
    opts.out_root (1,1) string = ""
    opts.group_mask (1,1) string = ""
    opts.min_shift_acf_threshold (1,1) double = 0.1
    opts.min_shift_floor (1,1) double = 20
end
    addpath('../');
    constants();
    global res_path data_path commonmask_path pkg_folder stimuli_path;
    addpath(fullfile(pkg_folder, 'code'), fullfile(pkg_folder, 'code', 'utils'), fullfile(pkg_folder, 'code', 'core'), ...
        fullfile(pkg_folder, 'code', 'searchlight'));
    folder = resolve_folder(folder, res_path);
    params = getfield(load(fullfile(folder, "params.mat"), 'params'), 'params');
    target_model = string(params.target_model);
    if contains(target_model, "pca2sphere")
        model_kind = "pca2sphere";
    elseif contains(target_model, "mean2mean")
        model_kind = "mean2mean";
    else
        error("%s: target model %s -- implemented for Searchlight_CanonCorr_pca2sphere and " + ...
            "Searchlight_Corr_mean2mean.", folder, target_model);
    end
    radius = opts.radius;
    ti = find(params.radius == radius, 1);
    if isempty(ti)
        error("%s has no radius %g.", folder, radius);
    end
    first_dir = fullfile(folder, "wscv", "temporal_null_firstlevel");
    channels = opts.channels;
    nb_ch = numel(channels);
    stats_file = @(fam, ch) fullfile(folder, "wscv", "group", sprintf("temporal_null_firstlevel_stats_%s_rad%d_ch_%s.mat", ...
        fam, radius, ch));

    families_all = reshape(string(params.feature_names), 1, []);
    families = opts.families;
    if isempty(families)
        has_stats = arrayfun(@(f) all(arrayfun(@(ch) isfile(stats_file(f, ch)), channels)), families_all);
        if ~any(has_stats)
            error("%s holds no first-level group stats for radius %g.", folder, radius);
        end
        if any(~has_stats)
            fprintf("no first-level results for [%s] -- left out.\n", strjoin(families_all(~has_stats), ", "));
        end
        families = families_all(has_stats);
    end
    missing = families(~ismember(families, families_all));
    if ~isempty(missing)
        error("[%s] not in %s's params.mat.", strjoin(missing, ", "), folder);
    end
    nb_fam = numel(families);

    subjects = strings(1, 0);
    for f = families
        for ch = channels
            if isfile(stats_file(f, ch))
                subjects = string(getfield(load(stats_file(f, ch), 'subjects'), 'subjects'));
                subjects = reshape(subjects, 1, []);
                break
            end
        end
        if ~isempty(subjects), break, end
    end
    if isempty(subjects)
        found = dir(fullfile(first_dir, "sub-*"));
        subjects = string(regexprep({found([found.isdir]).name}, '^sub-', ''));
    end
    nb_sub = numel(subjects);
    if nb_sub == 0
        error("no first-level subjects in %s.", first_dir);
    end

    if strlength(opts.seed_dir) == 0
        opts.seed_dir = string(fullfile(data_path, 'voxel_qc', 'seeds'));
    end
    if ~isfile(fullfile(opts.seed_dir, "seeds.mat"))
        error("no seeds.mat in %s: run extract_seed_ts(""%s"") where the images are.", ...
            opts.seed_dir, folder);
    end
    D = load(fullfile(opts.seed_dir, "seeds.mat"), 'seeds', 'subjects');
    % seed voxels of the folder, found among the seeds extracted from the images
    source_idx = folder_seed_indices(folder, first_dir, opts.common_mask_file, commonmask_path);
    seed_no = zeros(1, nb_ch);
    seed_labels = strings(1, nb_ch);
    for c = 1:nb_ch
        region_index = 1 + (channels(c) == "left");
        idx = source_idx{region_index};
        j = find(arrayfun(@(s) isequal(double(s.indices(:)), double(idx(:))), D.seeds));
        if isempty(j)
            error("%s's seed for channel %s (%d voxels) is not among the seeds of %s: rerun " + ...
                "extract_seed_ts with this folder, or pass 'common_mask_file' (the grid the folder was fitted on).", ...
                folder, channels(c), numel(idx), opts.seed_dir);
        end
        seed_no(c) = j(1);
        seed_labels(c) = seed_label(folder, channels(c));
    end
    missing = subjects(~ismember(subjects, string(D.subjects)) | ~arrayfun(@(s) isfile(fullfile(opts.seed_dir, ...
        s + "_seed_timeseries.mat")), subjects));
    if ~isempty(missing)
        error("no seed series for [%s] in %s.", strjoin(missing, ", "), opts.seed_dir);
    end

    % regressors of each family and min shift of the first level
    F = cell(nb_ch, nb_fam);
    min_shift = zeros(nb_ch, nb_fam);
    for c = 1:nb_ch
        for f = 1:nb_fam
            fi = find(families_all == families(f), 1);
            F{c, f} = double(single(params.feature_regressors{fi}(:, :, 1 + (channels(c) == "right"))));
            min_shift(c, f) = first_level_min_shift(stats_file(families(f), channels(c)), first_dir, subjects, ...
                families(f), radius, channels(c), F{c, f}, opts);
        end
    end
    T = size(F{1, 1}, 1);
    do_runs = ~isempty(opts.run_lengths);
    if do_runs && sum(opts.run_lengths) ~= T
        error("run_lengths sum to %d, the series has %d time points.", sum(opts.run_lengths), T);
    end
    nb_runs = numel(opts.run_lengths);

    if strlength(opts.qc_dir) == 0
        opts.qc_dir = string(fullfile(data_path, 'voxel_qc'));
    end
    qc = load_qc(opts.qc_dir, opts.qc_criterion, subjects);
    if strlength(opts.design_dir) == 0
        opts.design_dir = string(fullfile(stimuli_path, '1D'));
    end
    design = load_design(opts.design_dir, subjects(1), opts.run_lengths, T);

    % log of the statistic at every lag, for each subject, channel and family
    logV = repmat({zeros(T, nb_sub)}, nb_ch, nb_fam);
    logR2 = cell(nb_ch, nb_fam);
    logVrun = cell(nb_ch, nb_fam);
    atx = cell(nb_ch, nb_fam);
    for c = 1:nb_ch
        for f = 1:nb_fam
            logR2{c, f} = zeros(T, nb_sub, size(F{c, f}, 2));
            if do_runs
                logVrun{c, f} = zeros(T, nb_sub, nb_runs);
                atx{c, f} = zeros(T, nb_sub);
            end
        end
    end
    nb_comp = nan(nb_ch, nb_sub);
    recomputed = false(nb_ch, nb_sub);
    checked = false;
    checked_runs = false;
    t_start = tic;
    % seed series of each subject, statistic at every lag
    for si = 1:nb_sub
        S = load(fullfile(opts.seed_dir, subjects(si) + "_seed_timeseries.mat"), 'series', 'seed_indices');
        if ~isequal(S.seed_indices, {D.seeds.indices})
            error("%s holds other seeds than seeds.mat -- rerun extract_seed_ts.", ...
                subjects(si) + "_seed_timeseries.mat");
        end
        for c = 1:nb_ch
            X = zscore(double(S.series{seed_no(c)}), 0, 1);
            if size(X, 1) ~= T
                error("%s: %d time points in the seed series, %d in the regressors.", subjects(si), ...
                    size(X, 1), T);
            end
            if model_kind == "pca2sphere"
                [P, recomputed(c, si)] = seed_components(X, first_dir, subjects(si), channels(c), radius, ti, folder);
            else
                P = mean(X, 2);
            end
            nb_comp(c, si) = size(P, 2);
            for f = 1:nb_fam
                [V, R2] = seed_locking_lags(P, F{c, f});
                if ~checked
                    check_lags(P, F{c, f}, V, R2);
                    checked = true;
                end
                logV{c, f}(:, si) = log(max(V, realmin));
                logR2{c, f}(:, si, :) = reshape(log(max(R2, realmin)), T, 1, []);
                if do_runs
                    [Vr, rx, rp] = seed_locking_runs(P, F{c, f}, opts.run_lengths);
                    if ~checked_runs
                        check_runs(P, F{c, f}, opts.run_lengths, Vr, rp);
                        checked_runs = true;
                    end
                    logVrun{c, f}(:, si, :) = reshape(log(max(Vr, realmin)), T, 1, nb_runs);
                    atx{c, f}(:, si) = atanh(min(max(rx, -1 + 1e-7), 1 - 1e-7));
                end
            end
        end
        fprintf("%s (%d/%d) done [%s elapsed]\n", subjects(si), si, nb_sub, string(duration(0, 0, toc(t_start))));
    end
    if any(recomputed, 'all')
        warning("%d subject-channel(s) had no pca_on_source file; their seed components were " + ...
            "recomputed with pca() on the z-scored seed voxels.", nnz(recomputed));
    end

    if strlength(opts.out_root) == 0
        opts.out_root = fullfile(folder, "wscv", "seed_locking");
    end
    if ~isfolder(opts.out_root)
        mkdir(opts.out_root);
    end
    % tests, links and files of each channel and family
    rows_sum = cell(nb_ch, nb_fam);
    rows_sub = cell(nb_ch, nb_fam);
    p_main = nan(nb_ch, nb_fam);
    max_k = max(cellfun(@(x) size(x, 2), F(:)));
    for c = 1:nb_ch
        ch = channels(c);
        for f = 1:nb_fam
            fam = families(f);
            L = min_shift(c, f);
            k = size(F{c, f}, 2);
            R = struct();
            R.main = lag_test(logV{c, f}, L);
            R.reg = arrayfun(@(a) lag_test(logR2{c, f}(:, :, a), L), 1:k);
            if do_runs
                R.run = arrayfun(@(r) lag_test(logVrun{c, f}(:, :, r), L), 1:nb_runs);
                R.cross = lag_test(atx{c, f}, L);
            end
            [prev_map, prev_hpdi, n_sig] = bayesian_prevalence(R.main.p, opts.alpha);
            n_holm = holm_count(R.main.p, opts.alpha);
            p_binom = 1 - binocdf(n_sig - 1, nb_sub, opts.alpha);
            p_main(c, f) = R.main.p_group;
            lm = map_link(first_dir, fam, radius, ch, subjects, logV{c, f}, L, R.main.z, opts.link_maps);
            ls = share_link(folder, stats_file(fam, ch), fam, radius, ch, subjects, R.main.z, opts.link_shares, ...
                opts.link_deviates, first_dir, opts.group_mask);
            sm = shape_links(ls, lm, qc);

            out = struct('subjects', subjects, 'seed', seed_labels(c), 'channel', ch, 'family', fam, ...
                'model', model_kind, 'min_shift', L, 'draws', R.main.draws, 'n_components', nb_comp(c, :), ...
                'log_V', single(logV{c, f}), 'z', R.main.z, 'p', R.main.p, 'z_draws', single(R.main.zd), ...
                'G_obs', R.main.G0, 'G_draws', R.main.Gd, 'p_group', R.main.p_group, ...
                'z_reg', reshape([R.reg.z], nb_sub, k), 'p_reg', reshape([R.reg.p], nb_sub, k), 'p_group_reg', [R.reg.p_group], ...
                'prevalence_map', prev_map, 'prevalence_hpdi', prev_hpdi, 'n_sig', n_sig, 'n_holm', n_holm, ...
                'p_binom', p_binom, 'alpha', opts.alpha, 'map_link', lm, 'share_link', ls);
            if do_runs
                out.run_lengths = opts.run_lengths;
                out.z_run = reshape([R.run.z], nb_sub, nb_runs);
                out.p_run = reshape([R.run.p], nb_sub, nb_runs);
                out.p_group_run = [R.run.p_group];
                out.rho_x = tanh(atx{c, f}(1, :));
                out.z_x = R.cross.z;
                out.p_x = R.cross.p;
                out.p_group_x = R.cross.p_group;
                out.atanh_rho_x = single(atx{c, f});
            end
            save(fullfile(opts.out_root, sprintf("seed_locking_%s_rad%d_ch_%s.mat", fam, radius, ch)), '-struct', 'out', '-v7');

            base = table(repmat(seed_labels(c), nb_sub, 1), repmat(ch, nb_sub, 1), repmat(fam, nb_sub, 1), subjects(:), ...
                exp(logV{c, f}(1, :))', R.main.z(:), R.main.p(:), ...
                'VariableNames', ["seed", "channel", "family", "subject", "V0", "z_lock", "p_lock"]);
            for a = 1:max_k
                if a <= k
                    base.("z_reg" + a) = R.reg(a).z(:);
                    base.("p_reg" + a) = R.reg(a).p(:);
                else
                    base.("z_reg" + a) = nan(nb_sub, 1);
                    base.("p_reg" + a) = nan(nb_sub, 1);
                end
            end
            if do_runs
                for r = 1:nb_runs
                    base.("z_run" + r) = R.run(r).z(:);
                    base.("p_run" + r) = R.run(r).p(:);
                end
                base.rho_x = tanh(atx{c, f}(1, :))';
                base.z_x = R.cross.z(:);
                base.p_x = R.cross.p(:);
            end
            base = [base, struct2table(lm.subject), struct2table(ls.subject), struct2table(qc)];
            rows_sub{c, f} = base;

            s = table(seed_labels(c), ch, fam, string(model_kind), k, median(nb_comp(c, :)), L, nb_sub, numel(R.main.draws), ...
                mean(R.main.z), R.main.p_group, NaN, n_sig, p_binom, prev_map, prev_hpdi(1), prev_hpdi(2), n_holm, ...
                'VariableNames', ["seed", "channel", "family", "model", "k", "n_components", "min_shift", "n_subjects", ...
                "n_draws", "mean_z_lock", "p_group", "p_group_holm", "n_sig", "p_binom", "prevalence_map", ...
                "prevalence_lo", "prevalence_hi", "n_holm"]);
            for a = 1:max_k
                if a <= k
                    s.("p_group_reg" + a) = R.reg(a).p_group;
                    s.("n_sig_reg" + a) = nnz(R.reg(a).p < opts.alpha);
                else
                    s.("p_group_reg" + a) = NaN;
                    s.("n_sig_reg" + a) = NaN;
                end
            end
            if do_runs
                for r = 1:nb_runs
                    s.("n_sig_run" + r) = nnz(R.run(r).p < opts.alpha);
                    s.("p_group_run" + r) = R.run(r).p_group;
                end
                s.median_rho_x = median(tanh(atx{c, f}(1, :)));
                s.n_sig_x = nnz(R.cross.p < opts.alpha);
                s.p_group_x = R.cross.p_group;
            end
            s = [s, struct2table(lm.summary), struct2table(ls.summary), struct2table(sm)];
            rows_sum{c, f} = s;
            fprintf("%s %s -- mean z %.2f, group p %.4g, %d/%d subjects p < %.2g, prevalence %.2f [%.2f, %.2f]\n", ...
                seed_labels(c), fam, mean(R.main.z), R.main.p_group, n_sig, nb_sub, opts.alpha, prev_map, ...
                prev_hpdi(1), prev_hpdi(2));
        end
    end
    summary = vertcat(rows_sum{:});
    summary.p_group_holm = holm_adjust(summary.p_group);
    participants = vertcat(rows_sub{:});
    writetable(participants, fullfile(opts.out_root, sprintf("seed_locking_participants_rad%d_n%d.csv", radius, nb_sub)));
    writetable(summary, fullfile(opts.out_root, sprintf("seed_locking_summary_rad%d_n%d.csv", radius, nb_sub)));
    if design.ok
        writetable(design_position(design, F(1, :), families), fullfile(opts.out_root, "seed_locking_design_position.csv"));
    end
    fprintf("results in %s\n", opts.out_root);
end

function R = lag_test(a, L)
% a is [lags x subjects]: z and rank p of lag 0 among the lags L .. T - L
    T = size(a, 1);
    null_rows = (L:T - L) + 1;
    ref = a(null_rows, :);
    R.z = (a(1, :) - mean(ref, 1)) ./ std(ref, 0, 1);
    R.p = (1 + sum(ref >= a(1, :), 1)) / (numel(null_rows) + 1);
    R.draws = (L:T - L)';
    R.zd = equivariant_lag_z(a, R.draws, L);
    R.G0 = mean(R.z);
    R.Gd = mean(R.zd, 2);
    R.p_group = (1 + nnz(R.Gd >= R.G0)) / (numel(R.Gd) + 1);
end

function L = first_level_min_shift(file, first_dir, subjects, fam, radius, ch, F, opts)
% min_shift of the first level, else from the autocorrelation of the family
    S = load_if_present(file, 'min_shift');
    if isfield(S, 'min_shift')
        L = double(S.min_shift);
        return
    end
    for s = subjects
        S = load_if_present(fullfile(first_dir, "sub-" + s, sprintf("stats_%s_rad%d_ch_%s.mat", fam, radius, ch)), ...
            'min_shift_used');
        if isfield(S, 'min_shift_used')
            L = double(S.min_shift_used);
            return
        end
    end
    L = min_shift_from_acf(single(F(:, 1)), opts.min_shift_acf_threshold, opts.min_shift_floor);
    fprintf("no first-level min_shift for %s/%s -- derived from its autocorrelation: %d TR.\n", fam, ch, L);
end

function S = load_if_present(file, name)
    S = struct();
    if ~isfile(file)
        return
    end
    w = warning('off', 'MATLAB:load:variableNotFound');
    restore = onCleanup(@() warning(w));
    S = load(file, name);
end

function [P, recomputed] = seed_components(X, first_dir, sub, ch, radius, ti, folder)
% seed components as the first level made them, else a new pca
    ch_indx = 1 + (ch == "right");
    file = fullfile(first_dir, "sub-" + sub, sprintf("pca_on_source_ch_%s_rad_%d.mat", ch, radius));
    recomputed = ~isfile(file);
    if ~recomputed
        S = load(file, 'pca_on_source', 'pca_source_mu_ch', 'pca_source_sigma_ch');
        coeff = double(S.pca_on_source{ti, ch_indx});
        mu = double(S.pca_source_mu_ch{ti, ch_indx});
        sg = double(S.pca_source_sigma_ch{ti, ch_indx});
        if size(coeff, 1) ~= size(X, 2)
            error("%s: %d seed voxels in the series, %d rows of pca_on_source.", file, size(X, 2), ...
                size(coeff, 1));
        end
        P = ((X - mu) ./ sg) * coeff;
    else
        template = load_template(folder, radius);
        [~, P] = pca(X, 'NumComponents', min(template.maxnbvx, size(X, 2)));
    end
    C = corrcoef(P);
    off = max(abs(C - eye(size(C))), [], 'all');
    if off > 1e-3
        error("%s, channel %s: the seed components are correlated (max |r| %.2g off the diagonal) -- " + ...
            "wrong voxel order or scaling.", sub, ch, off);
    end
end

function idx = folder_seed_indices(folder, first_dir, common_mask_file, commonmask_path)
% seed voxels of each channel, from a first level model or masks.mat
    found = dir(fullfile(first_dir, "sub-*", "model.mat"));
    if ~isempty(found)
        model = getfield(load(fullfile(found(1).folder, found(1).name), 'model'), 'model');
        idx = cellfun(@(m) find(m ~= 0), model.sourceRegionMask, 'UniformOutput', false);
        return
    end
    if strlength(common_mask_file) == 0
        common_mask_file = string(commonmask_path);
    end
    masks = getfield(load(fullfile(folder, "masks.mat"), 'masks'), 'masks');
    common = getfield(load(common_mask_file, 'common_mask'), 'common_mask') ~= 0;
    if ~isequal(size(common), size(masks.roi1_mask{1}))
        error("%s does not match the grid of %s's masks.", common_mask_file, folder);
    end
    idx = cellfun(@(m) find((m ~= 0) & common), masks.roi1_mask, 'UniformOutput', false);
end

function lm = map_link(first_dir, fam, radius, ch, subjects, a, L, z_lock, enabled)
% seed locking against the npcstd map (median and spread) at the draws
    n = numel(subjects);
    nanv = nan(n, 1);
    lm.subject = struct('rho_draws_loc', nanv, 'rho_draws_scale', nanv, 'z_map_loc', nanv, 'p_map_loc', nanv, ...
        'z_map_scale', nanv, 'p_map_scale', nanv);
    lm.summary = struct('median_rho_draws_scale', NaN, 'n_rho_draws_scale_pos', NaN, 'median_rho_draws_loc', NaN, ...
        'n_map_loc_sig', NaN, 'n_map_scale_sig', NaN, 'rho_zlock_zmaploc', NaN, 'rho_zlock_zmapscale', NaN);
    lm.draws = zeros(0, 1);
    lm.lock_z_draws = zeros(0, n, 'single');
    lm.loc_draws = zeros(0, n, 'single');
    lm.scale_draws = zeros(0, n, 'single');
    lm.loc_obs = nan(1, n);
    lm.scale_obs = nan(1, n);
    file = fullfile(first_dir, sprintf("npcstd_%s_rad%d_ch_%s.mat", fam, radius, ch));
    if ~enabled || ~isfile(file)
        return
    end
    vars = who('-file', file);
    if ~all(ismember(["subjects", "std_loc_obs", "std_scale_obs", "std_loc_draws", "std_scale_draws", "draws"], vars))
        return
    end
    A = load(file, 'subjects', 'std_loc_obs', 'std_scale_obs', 'std_loc_draws', 'std_scale_draws', 'draws');
    [found, order] = ismember(subjects, string(A.subjects));
    draws = double(A.draws(:));
    T = size(a, 1);
    if ~all(found) || any(draws < L | draws > T - L)
        warning("%s: other subjects or draws outside [%d, %d] -- map link skipped.", file, L, T - L);
        return
    end
    zl = equivariant_lag_z(a, draws, L);
    loc = A.std_loc_draws(:, order);
    scale = A.std_scale_draws(:, order);
    loc0 = A.std_loc_obs(order);
    scale0 = A.std_scale_obs(order);
    lm.draws = draws;
    lm.lock_z_draws = single(zl);
    lm.loc_draws = single(loc);
    lm.scale_draws = single(scale);
    lm.loc_obs = double(loc0(:))';
    lm.scale_obs = double(scale0(:))';
    for i = 1:n
        lm.subject.rho_draws_loc(i) = corr(zl(:, i), loc(:, i), 'Type', 'Spearman');
        lm.subject.rho_draws_scale(i) = corr(zl(:, i), scale(:, i), 'Type', 'Spearman');
    end
    nd = numel(draws);
    lm.subject.z_map_loc = ((loc0 - mean(loc, 1)) ./ std(loc, 0, 1))';
    lm.subject.p_map_loc = ((1 + sum(loc >= loc0, 1)) / (nd + 1))';
    lm.subject.z_map_scale = ((scale0 - mean(scale, 1)) ./ std(scale, 0, 1))';
    lm.subject.p_map_scale = ((1 + sum(scale >= scale0, 1)) / (nd + 1))';
    lm.summary.median_rho_draws_scale = median(lm.subject.rho_draws_scale);
    lm.summary.n_rho_draws_scale_pos = nnz(lm.subject.rho_draws_scale > 0);
    lm.summary.median_rho_draws_loc = median(lm.subject.rho_draws_loc);
    lm.summary.n_map_loc_sig = nnz(lm.subject.p_map_loc < 0.05);
    lm.summary.n_map_scale_sig = nnz(lm.subject.p_map_scale < 0.05);
    lm.summary.rho_zlock_zmaploc = corr(z_lock(:), lm.subject.z_map_loc, 'Type', 'Spearman');
    lm.summary.rho_zlock_zmapscale = corr(z_lock(:), lm.subject.z_map_scale, 'Type', 'Spearman');
end

function ls = share_link(folder, stats_file, fam, radius, ch, subjects, z_lock, enabled, link_deviates, first_dir, ...
        group_mask)
% share of each subject in the npc and npcstd statistic, and the loss without it
    n = numel(subjects);
    nanv = nan(n, 1);
    ls.subject = struct('share_npc', nanv, 'loss_npc', nanv, 'share_npcstd', nanv, 'loss_npcstd', nanv, ...
        'dev_z_npc', nanv, 'dev_others_z_npc', nanv, 'dev_null_sd_ratio_npc', nanv, 'dev_z_others_sd_npc', nanv);
    ls.summary = struct('n_npc', NaN, 'x_obs_err_npc', NaN, 'top_subject_npc', "", 'top_share_npc', NaN, ...
        'rho_share_npc_zlock', NaN, 'named_npc', "", 'kept_without_named_npc', NaN, 'named_lock_rank_npc', NaN, ...
        'rho_loss_npc_zlock', NaN, 'top_dev_z_npc', NaN, 'top_dev_others_z_npc', NaN, 'top_dev_null_sd_ratio_npc', NaN, ...
        'top_dev_z_others_sd_npc', NaN, ...
        'n_npcstd', NaN, 'x_obs_err_npcstd', NaN, 'top_subject_npcstd', "", 'top_share_npcstd', NaN, ...
        'rho_share_npcstd_zlock', NaN, 'named_npcstd', "", 'kept_without_named_npcstd', NaN, ...
        'named_lock_rank_npcstd', NaN, 'rho_loss_npcstd_zlock', NaN);
    if ~enabled || ~isfile(stats_file)
        return
    end
    roots = [fullfile(folder, "wscv", "group"), fullfile(folder, "wscv", "group_npcstd")];
    if strlength(group_mask) > 0
        roots = [fullfile(folder, "wscv", "group_masked", group_mask), ...
            fullfile(folder, "wscv", "group_masked_npcstd", group_mask)];
        if ~isfolder(roots(1))
            error("No masked group results for %s in %s.", group_mask, folder);
        end
    end
    files = [fullfile(roots(1), sprintf("temporal_null_firstlevel_npc_%s_rad%d_ch_%s", fam, radius, ch), ...
        "npc_stats.mat"), fullfile(roots(2), sprintf("temporal_null_firstlevel_npcstd_%s_rad%d_ch_%s", ...
        fam, radius, ch), "npc_stats.mat")];
    if ~any(isfile(files))
        return
    end
    G = load(stats_file, 'subjects', 'center_indices', 'z_parametric');
    stat_subjects = string(G.subjects(:))';
    [found, order] = ismember(subjects, stat_subjects);
    if ~all(found)
        warning("%s: other subjects -- share link skipped.", stats_file);
        return
    end
    names = ["npc", "npcstd"];
    for v = 1:2
        if ~isfile(files(v))
            continue
        end
        vars = ["fivecent", "center_indices", "X_obs", "maxstat"];
        if v == 2
            vars = [vars, "std_loc_obs", "std_scale_obs", "subjects"];
        end
        N = load(files(v), vars{:});
        [in, col] = ismember(N.center_indices(:), G.center_indices(:));
        if ~all(in)
            warning("%s: centres missing from the group stats -- skipped.", files(v));
            continue
        end
        z = G.z_parametric(:, col);
        if v == 2
            [ok, o2] = ismember(stat_subjects, string(N.subjects));
            if ~all(ok)
                warning("%s holds other subjects -- skipped.", files(v));
                continue
            end
            z = (z - N.std_loc_obs(o2)') ./ N.std_scale_obs(o2)';
        end
        t = -2 * log(max(normcdf(-z), realmin));
        X = sum(t, 1);
        err = max(abs(X(:) - N.X_obs(:)) ./ max(1, abs(N.X_obs(:))));
        if err > 1e-6
            warning("%s is not reproduced from %s -- %s share link skipped (stale results?).", ...
                files(v), stats_file, names(v));
            continue
        end
        ls.summary.("x_obs_err_" + names(v)) = err;
        pass = logical(N.fivecent(:))';
        ls.summary.("n_" + names(v)) = nnz(pass);
        if ~any(pass)
            continue
        end
        share = mean(t(order, pass) ./ X(pass), 2);
        if v == 1 && link_deviates
            dev = deviate_link(first_dir, fam, radius, ch, subjects, N.center_indices(pass), z(order, pass));
            for name = string(fieldnames(dev))'
                ls.subject.(name) = dev.(name);
            end
            [~, it] = max(share);
            for name = string(fieldnames(dev))'
                ls.summary.("top_" + name) = dev.(name)(it);
            end
        end
        thr = prctile(N.maxstat, 95);
        loss = nnz(pass) - sum((X(pass) - t(order, pass)) > thr, 2);
        ls.subject.("share_" + names(v)) = share;
        ls.subject.("loss_" + names(v)) = loss;
        [top, it] = max(share);
        ls.summary.("top_subject_" + names(v)) = subjects(it);
        ls.summary.("top_share_" + names(v)) = top;
        ls.summary.("rho_share_" + names(v) + "_zlock") = corr(share, z_lock(:), 'Type', 'Spearman');
        [most, in] = max(loss);
        ls.summary.("named_" + names(v)) = subjects(in);
        ls.summary.("kept_without_named_" + names(v)) = nnz(pass) - most;
        ls.summary.("named_lock_rank_" + names(v)) = 1 + nnz(z_lock > z_lock(in));
        if std(loss) > 0
            ls.summary.("rho_loss_" + names(v) + "_zlock") = corr(loss, z_lock(:), 'Type', 'Spearman');
        end
    end
end

function dev = deviate_link(first_dir, fam, radius, ch, subjects, centres, z)
% deviate of each subject at the significant centers against the other subjects
    n = numel(subjects);
    nanv = nan(n, 1);
    dev = struct('dev_z_npc', nanv, 'dev_others_z_npc', nanv, 'dev_null_sd_ratio_npc', nanv, 'dev_z_others_sd_npc', nanv);
    centres = double(centres(:));
    sd = zeros(n, numel(centres));
    for i = 1:n
        file = fullfile(first_dir, "sub-" + subjects(i), sprintf("stats_%s_rad%d_ch_%s.mat", fam, radius, ch));
        if ~isfile(file)
            warning("%s is missing -- deviate link skipped.", file);
            return
        end
        if i == 1
            S = load(file, 'center_indices', 'null_sd', 'null_mean', 'corr_res_real');
        else
            S = load(file, 'center_indices', 'null_sd');
        end
        [in, pos] = ismember(centres, double(S.center_indices(:)));
        if ~all(in)
            warning("%s lacks %d of the significant centres -- deviate link skipped.", file, nnz(~in));
            return
        end
        sd(i, :) = reshape(double(S.null_sd(pos)), 1, []);
        if i == 1
            zeta = atanh(min(max(double(S.corr_res_real(pos)), -1 + 1e-7), 1 - 1e-7));
            z1 = (reshape(double(S.null_mean(pos)), 1, []) - reshape(zeta, 1, [])) ./ sd(1, :);
            if max(abs(z1 - z(1, :))) > 1e-6 * max(1, max(abs(z(1, :))))
                warning("%s: its deviates differ from the group stats' -- deviate link skipped " + ...
                    "(stale results?).", file);
                return
            end
        end
    end
    drop = z .* sd;
    out = nan(n, 4);
    for i = 1:n
        others = [1:i - 1, i + 1:n];
        ref_sd = median(sd(others, :), 1);
        out(i, :) = [median(z(i, :)), median(median(z(others, :), 1)), median(sd(i, :) ./ ref_sd), ...
            median(drop(i, :) ./ ref_sd)];
    end
    dev = struct('dev_z_npc', out(:, 1), 'dev_others_z_npc', out(:, 2), 'dev_null_sd_ratio_npc', out(:, 3), ...
        'dev_z_others_sd_npc', out(:, 4));
end

function sm = shape_links(ls, lm, qc)
% correlations of the shares with the map shift, widening and data quality
    sm = struct();
    metrics = ["median_log_sd", "iqr_log_sd", "flag_rate"];
    for v = ["npc", "npcstd"]
        share = ls.subject.("share_" + v);
        sm.("rho_share_" + v + "_zmaploc") = spearman_ok(share, lm.subject.z_map_loc);
        sm.("rho_share_" + v + "_zmapscale") = spearman_ok(share, lm.subject.z_map_scale);
        for m = metrics
            sm.("rho_share_" + v + "_qc_" + m) = spearman_ok(share, qc.("qc_" + m));
        end
    end
end

function r = spearman_ok(x, y)
    r = NaN;
    if all(isfinite(x)) && all(isfinite(y)) && numel(x) > 2 && std(x) > 0 && std(y) > 0
        r = corr(x(:), y(:), 'Type', 'Spearman');
    end
end

function qc = load_qc(qc_dir, criterion, subjects)
% data quality of each subject from voxel_qc: median and iqr of log sd, flag rate
    n = numel(subjects);
    qc = struct('qc_median_log_sd', nan(n, 1), 'qc_iqr_log_sd', nan(n, 1), 'qc_flag_rate', nan(n, 1));
    metrics_file = fullfile(qc_dir, "voxel_qc_metrics.mat");
    if qc_dir == "none" || ~isfile(metrics_file)
        if qc_dir ~= "none"
            fprintf("no %s -- data-quality link skipped.\n", metrics_file);
        end
        return
    end
    M = load(metrics_file, 'metrics', 'subjects');
    [found, col] = ismember(subjects, string(M.subjects));
    if ~all(found)
        warning("%s lacks [%s] -- data-quality link skipped.", metrics_file, strjoin(subjects(~found), ", "));
        return
    end
    log_sd = log(double(M.metrics.sd(:, col)));
    qc.qc_median_log_sd = median(log_sd, 1)';
    qc.qc_iqr_log_sd = iqr(log_sd, 1)';
    flags_file = fullfile(qc_dir, criterion, "outlier_flags.mat");
    if ~isfile(flags_file)
        fprintf("no %s -- flag rates left out.\n", flags_file);
        return
    end
    Fl = load(flags_file, 'flags', 'subjects');
    [found, col] = ismember(subjects, string(Fl.subjects));
    if all(found)
        qc.qc_flag_rate = mean(Fl.flags(:, col), 1)';
    else
        warning("%s lacks [%s] -- flag rates left out.", flags_file, strjoin(subjects(~found), ", "));
    end
end

function design = load_design(design_dir, subject, run_lengths, T)
% excerpt onsets and positions of the design (the same for every subject)
    design = struct('ok', false);
    onset_file = fullfile(design_dir, subject + "_run-all_stims_times.01.1D");
    if design_dir == "none" || isempty(run_lengths) || ~isfile(onset_file)
        if design_dir ~= "none" && ~isempty(run_lengths)
            fprintf("no %s -- design check skipped.\n", onset_file);
        end
        return
    end
    onsets = sscanf(fileread(onset_file), '%f')';
    names = strings(1, 0);
    run = zeros(1, 0);
    position = zeros(1, 0);
    for r = 1:numel(run_lengths)
        events = readtable(fullfile(design_dir, sprintf("%s_task-wn_run-%02d_events.tsv", subject, r)), ...
            'FileType', 'text', 'Delimiter', '\t', 'TextType', 'string');
        track = erase(strtrim(events.Track(:))', ".wav");
        names = [names, track];
        run = [run, r * ones(1, numel(track))];
        position = [position, 1:numel(track)];
    end
    starts = [0, cumsum(run_lengths(1:end - 1))];
    if numel(onsets) ~= numel(names) || any(onsets < starts(run)) || any(onsets >= starts(run) + run_lengths(run)) ...
            || any(diff(onsets) <= 0)
        warning("%s: %d onsets for %d excerpts, or onsets outside their runs -- design check skipped.", ...
            onset_file, numel(onsets), numel(names));
        return
    end
    design = struct('ok', true, 'onsets', onsets, 'stops', [onsets(2:end), T], 'names', names, 'run', run, ...
        'position', position);
end

function D = design_position(design, F, families)
% Spearman correlation of the excerpt means of each regressor with the position
    rows = cell(0, 1);
    nb_runs = max(design.run);
    for f = 1:numel(families)
        X = F{f};
        em = zeros(numel(design.onsets), size(X, 2));
        for e = 1:numel(design.onsets)
            em(e, :) = mean(X(design.onsets(e) + 1:design.stops(e), :), 1);
        end
        for a = 1:size(X, 2)
            row = table(families(f), a, 'VariableNames', ["family", "regressor"]);
            for r = 1:nb_runs
                in = design.run == r;
                row.("rho_position_run" + r) = corr(em(in, a), design.position(in)', 'Type', 'Spearman');
            end
            if nb_runs == 2
                e1 = find(design.run == 1);
                e2 = find(design.run == 2);
                [ok, j] = ismember(design.names(e1), design.names(e2));
                row.r_profile_runs = corr(em(e1(ok), a), em(e2(j(ok)), a));
            end
            rows{end + 1} = row;
        end
    end
    D = vertcat(rows{:});
end

function check_lags(P, F, V, R2)
% the fft statistic has to match canoncorr and regression at a few lags
    T = size(P, 1);
    for s = [0, randi([1, T - 1], 1, 3)]
        Fs = circshift(F, s, 1);
        [~, ~, r] = canoncorr(P, Fs);
        if abs(sum(r .^ 2) - V(s + 1)) > 1e-8 * max(1, V(s + 1))
            error("lag %d: Pillai's trace %.12g by FFT, %.12g by canoncorr -- do not trust results.", ...
                s, V(s + 1), sum(r .^ 2));
        end
        Pc = [ones(T, 1), P];
        for a = 1:size(F, 2)
            y = Fs(:, a) - mean(Fs(:, a));
            res = y - Pc * (Pc \ y);
            r2 = 1 - sum(res .^ 2) / sum(y .^ 2);
            if abs(r2 - R2(s + 1, a)) > 1e-8
                error("lag %d, regressor %d: R^2 %.12g by FFT, %.12g by regression.", s, a, R2(s + 1, a), r2);
            end
        end
    end
end

function check_runs(P, F, run_lengths, V_run, rho_pair)
% same for the statistics within each run
    T = size(P, 1);
    offsets = [0, cumsum(run_lengths(1:end - 1))];
    for s = [0, randi([1, T - 1], 1, 2)]
        Fs = circshift(F, s, 1);
        for r = 1:numel(run_lengths)
            ir = offsets(r) + (1:run_lengths(r));
            [Ar, Br, rr] = canoncorr(P(ir, :), Fs(ir, :));
            if abs(sum(rr .^ 2) - V_run(s + 1, r)) > 1e-7 * max(1, V_run(s + 1, r))
                error("lag %d, run %d: Pillai's trace %.12g, canoncorr %.12g.", s, r, V_run(s + 1, r), ...
                    sum(rr .^ 2));
            end
            for q = setdiff(1:numel(run_lengths), r)
                iq = offsets(q) + (1:run_lengths(q));
                u = (P(iq, :) - mean(P(iq, :), 1)) * Ar(:, 1);
                v = (Fs(iq, :) - mean(Fs(iq, :), 1)) * Br(:, 1);
                rho = corr(u, v);
                if abs(rho - rho_pair(s + 1, r, q)) > 1e-7
                    error("lag %d, run %d -> %d: %.10g, by canoncorr %.10g.", s, r, q, ...
                        rho_pair(s + 1, r, q), rho);
                end
            end
        end
    end
end

function n = holm_count(p, alpha)
% rejections of Holm's step-down procedure
    p = sort(p(~isnan(p)));
    m = numel(p);
    n = find(p(:) > alpha ./ (m - (1:m)' + 1), 1) - 1;
    if isempty(n)
        n = m;
    end
end

function q = holm_adjust(p)
    p = p(:);
    m = numel(p);
    [ps, order] = sort(p);
    adj = min(1, cummax((m - (1:m)' + 1) .* ps));
    q = nan(m, 1);
    q(order) = adj;
end

function folder = resolve_folder(folder, res_path)
    if ~isfolder(folder)
        folder = string(fullfile(res_path, folder));
    end
    folder = string(regexprep(folder, '[/\\]+$', ''));
    if ~isfile(fullfile(folder, "params.mat"))
        error("%s is not a results folder (no params.mat).", folder);
    end
end

function template = load_template(folder, radius)
    found = dir(fullfile(folder, "wscv", "temporal_null_firstlevel", "sub-*", "model.mat"));
    if ~isempty(found)
        model = getfield(load(fullfile(found(1).folder, found(1).name), 'model'), 'model');
        template = model.targetRoiTemplate{find(model.targetRadius == radius, 1)};
        return
    end
    params = getfield(load(fullfile(folder, "params.mat"), 'params'), 'params');
    k = find(params.radius == radius, 1);
    masks = getfield(load(fullfile(folder, "masks.mat"), 'masks'), 'masks');
    target = masks.roi2_mask;
    if iscell(target)
        target = target{1};
    end
    template = create_template(size(target), radius, params.padding(k));
end

function name = seed_name(folder)
    [~, base, ext] = fileparts(folder);
    base = string(base) + string(ext);
    name = extractBetween(base, "__", "_WSCV_");
    if isempty(name)
        name = base;
    end
    name = name(1);
end

function label = seed_label(folder, ch)
    hemi = "R";
    if ch == "right"
        hemi = "L";
    end
    label = seed_name(folder) + "_" + hemi;
end
