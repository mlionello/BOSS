function R = temporal_null_firstlevel(output_folder, radius, channel, feature, opts)
% temporal null, first level: residual correlation of every center against
% shifts of the feature, per subject, then npc / npcstd over the common centers

arguments
    output_folder (1,1) string
    radius (1,1) double
    channel string {mustBeMember(channel, ["left", "right"])}
    feature string
    opts.subjects string = string([])
    opts.n_subjects_default (1,1) double = 25
    opts.null_type (1,1) string {mustBeMember(opts.null_type, "circshift")} = "circshift"
    opts.run_npc_variant (1,1) logical = true
    opts.run_npcstd_variant (1,1) logical = false
    opts.npcstd_n_centers (1,1) double {mustBeInteger, mustBePositive} = 10000  % centers that standardize each map
    opts.n_npc_draws (1,1) double {mustBeInteger, mustBePositive} = 1000
    opts.exact (1,1) logical = true
    opts.n_shifts (1,1) double = 10000
    opts.min_shift (1,1) double = 0
    opts.min_shift_acf_threshold (1,1) double = 0.1
    opts.min_shift_floor (1,1) double = 20
    opts.chunk_size (1,1) double = 5000  % centers per chunk
    opts.max_batch_bytes (1,1) double = 1e9
    opts.target_model string = string([])
    opts.suffix_results = []
    opts.compare_parametric_z (1,1) logical = true
end

    addpath('../');
    constants();
    global pkg_folder;
    addpath(fullfile(pkg_folder, 'code'));
    addpath(fullfile(pkg_folder, 'code', 'utils'), ...
        fullfile(pkg_folder, 'code', 'core/'), ...
        fullfile(pkg_folder, 'code', 'searchlight/'));

    suffix = getSuffix(opts.suffix_results);
    load(fullfile(output_folder, "params.mat"), 'params');
    load(fullfile(output_folder, "masks.mat"), 'masks');

    if isempty(opts.target_model)
        opts.target_model = params.target_model;
    elseif string(opts.target_model) ~= string(params.target_model)
        error("this results folder was set up for %s, not %s -- its caches would mix the two models. " + ...
            "Use a folder set up for %s (run_npc_analysis's 'target_model' option creates one).", ...
            params.target_model, opts.target_model, opts.target_model);
    end
    is_mean2mean = string(opts.target_model) == "Searchlight_Corr_mean2mean";

    channel = unique(channel, 'stable');
    feature = unique(feature, 'stable');
    nb_ch = numel(channel);
    nb_feat = numel(feature);
    ch_idx_of = 1 + (channel == "right");

    for c = 1:nb_ch
        if ~any(masks.roi1_mask{1 + (channel(c) == "left")}, 'all')
            error("the seed mask of channel '%s' in %s is empty: the seed pattern this folder was set up with " + ...
                "matched no atlas label. Delete the folder and set it up again with a valid pattern.", ...
                channel(c), fullfile(output_folder, "masks.mat"));
        end
    end

    feature_names = string(params.feature_names);
    feat_idx = nan(1, nb_feat);
    for f = 1:nb_feat
        idx = find(feature_names == feature(f), 1);
        if isempty(idx)
            error("feature '%s' not among this run's feature_names = [%s]", ...
                feature(f), strjoin(feature_names, ", "));
        end
        feat_idx(f) = idx;
    end

    tag = null_tag(opts.null_type);
    npcstd_on = opts.run_npcstd_variant;
    if npcstd_on && (~opts.exact || ~opts.compare_parametric_z)
        error("the npcstd test needs the circular-shift null, opts.exact and opts.compare_parametric_z.");
    end
    nb_null_draws = opts.n_shifts;

    % regressors of each channel and the smallest shift allowed for them
    feat_full = cell(nb_ch, nb_feat);
    min_shift_of = nan(nb_ch, nb_feat);
    for f = 1:nb_feat
        for c = 1:nb_ch
            feat_full{c, f} = single(params.feature_regressors{feat_idx(f)}(:, :, ch_idx_of(c)));
            if opts.min_shift == 0
                min_shift_of(c, f) = min_shift_from_acf(feat_full{c, f}(:, 1), opts.min_shift_acf_threshold, opts.min_shift_floor);
                fprintf("auto min_shift for '%s'/%s = %d TR (acf threshold %.2f)\n", ...
                    feature(f), channel(c), min_shift_of(c, f), opts.min_shift_acf_threshold);
            else
                min_shift_of(c, f) = opts.min_shift;
            end
        end
    end

    T = size(feat_full{1, 1}, 1);
    % lags used as null draws of the group tests
    npc_draws = cell(nb_ch, nb_feat);
    for c = 1:nb_ch
        for f = 1:nb_feat
            nb_valid = T - 2 * min_shift_of(c, f) + 1;
            npc_draws{c, f} = round(linspace(min_shift_of(c, f), T - min_shift_of(c, f), min(opts.n_npc_draws, nb_valid)));
        end
    end

    % subjects
    [~, paths_nifti, sublist_all] = loadNiftiInfo("");
    sublist_all = string(sublist_all);
    if isempty(opts.subjects)
        sublist = sublist_all(1:min(opts.n_subjects_default, numel(sublist_all)));
    else
        sublist = opts.subjects(:)';
        assert(all(ismember(sublist, sublist_all)), "opts.subjects contains subjects not found by loadNiftiInfo.");
    end
    nb_subj = numel(sublist);

    root_dir = fullfile(output_folder, "wscv", "temporal_null_firstlevel");
    if ~exist(root_dir, 'dir')
        mkdir(root_dir);
    end

    fit_opts = struct('changed_features', params.changed_features, 'update_params', 0);

    % group results
    R = repmat(struct('channel', "", 'feature', "", 'subjects', sublist, 'center_indices', [], ...
        'corr_full', [], 'corr_res_real', [], 'z', [], 'min_shift', [], 'n_shifts', nb_null_draws, ...
        'exact', opts.exact, 'z_parametric', [], 'n_passing_npc', NaN), nb_ch, nb_feat);

    % skip the groups already on disk
    group_done = false(nb_ch, nb_feat);
    for c = 1:nb_ch
        for f = 1:nb_feat
            stats_out_file = group_stats_file(output_folder, feature(f), radius, channel(c), suffix, tag);
            group_done(c, f) = group_is_done(output_folder, feature(f), radius, channel(c), suffix, ...
                opts, stats_out_file, fieldnames(R), tag, sublist);
            if group_done(c, f) && nargout > 0
                R(c, f) = orderfields(load(stats_out_file), R(c, f));
            end
        end
    end
    if all(group_done, 'all')
        fprintf("every (channel, feature) group result is already on disk -- nothing to do.\n");
        return
    end

    % accumulators of the Fisher terms, kept so that a run can resume
    npc_on = opts.run_npc_variant && opts.compare_parametric_z;
    npc_subjects = repmat({strings(1, 0)}, nb_ch, nb_feat);
    npc_fresh = true(nb_ch, nb_feat);
    for c = 1:nb_ch
        for f = 1:nb_feat
            npc_file = npc_state_file(root_dir, tag, feature(f), radius, channel(c));
            if ~npc_on || group_done(c, f) || ~isfile(npc_file)
                continue
            end
            m = matfile(npc_file);
            subs = m.subjects;
            if ismember('u_rule', who('-file', npc_file)) && m.u_rule == npc_u_rule() ...
                    && isequal(m.draws, npc_draws{c, f}) && all(ismember(subs, sublist))
                npc_subjects{c, f} = subs;
                npc_fresh(c, f) = false;
            else
                warning("%s was built from other draws, other subjects or an older u-value rule -- rebuilding it.", npc_file);
            end
        end
    end

    npcstd_subjects = repmat({strings(1, 0)}, nb_ch, nb_feat);
    npcstd_fresh = true(nb_ch, nb_feat);
    for c = 1:nb_ch
        for f = 1:nb_feat
            npcstd_file = npcstd_state_file(root_dir, tag, feature(f), radius, channel(c));
            if ~npcstd_on || group_done(c, f) || ~isfile(npcstd_file)
                continue
            end
            m = matfile(npcstd_file);
            subs = m.subjects;
            if m.u_rule == npcstd_u_rule(opts.npcstd_n_centers) && isequal(m.draws, npc_draws{c, f}) ...
                    && all(ismember(subs, sublist))
                npcstd_subjects{c, f} = subs;
                npcstd_fresh(c, f) = false;
            else
                warning("%s was built from other draws, other subjects or another standardization -- rebuilding it.", npcstd_file);
            end
        end
    end

    % subject level: reuse the cached stats, compute the missing ones
    subj_stats = cell(nb_ch, nb_feat, nb_subj);
    first_model = [];

    for sub_i = 1:nb_subj
        sub_id = sublist(sub_i);
        sub_dir = fullfile(root_dir, "sub-" + sub_id);
        if ~exist(sub_dir, 'dir')
            mkdir(sub_dir);
        end

        pending = false(nb_ch, nb_feat);
        stats_file_of = strings(nb_ch, nb_feat);
        for c = 1:nb_ch
            for f = 1:nb_feat
                if group_done(c, f)
                    continue
                end
                stats_file_of(c, f) = fullfile(sub_dir, sprintf("stats%s_%s_rad%d_ch_%s.mat", tag, feature(f), radius, channel(c)));
                if (npc_on && ~ismember(sub_id, npc_subjects{c, f})) || ...
                        (npcstd_on && ~ismember(sub_id, npcstd_subjects{c, f}))
                    pending(c, f) = true;
                elseif isfile(stats_file_of(c, f))
                    s = load(stats_file_of(c, f), 'center_indices', 'corr_full', 'corr_res_real', 'pval', 'z', ...
                        'n_shifts_used', 'null_mean', 'null_sd', 'z_parametric', 'pval_parametric');
                    if ~isfield(s, 'n_shifts_used')
                        s.n_shifts_used = opts.n_shifts;
                    end
                    if opts.compare_parametric_z && ~isfield(s, 'pval_parametric')
                        pending(c, f) = true;
                        continue
                    end
                    pval_safe = min(s.pval, 1 - 1 / (s.n_shifts_used + 1));
                    s.z = -norminv(pval_safe);
                    subj_stats{c, f, sub_i} = s;
                else
                    pending(c, f) = true;
                end
            end
        end

        if ~any(pending, 'all')
            fprintf("sub-%s -- all %d combination(s) already cached, skipping.\n", sub_id, nb_ch * nb_feat);
            if isempty(first_model) && isfile(fullfile(sub_dir, "model.mat"))
                s = load(fullfile(sub_dir, "model.mat"), 'model');
                first_model = s.model;
            end
            continue
        end

        path_idx = find(sublist_all == sub_id, 1);
        fprintf("sub-%s (%d/%d) -- reading/z-scoring full series\n", sub_id, sub_i, nb_subj);
        nifti_image = single(niftiread(paths_nifti{path_idx}));
        nifti_image = zscore_inplace(nifti_image);

        init_model = init_params4model(sub_dir, params, masks, fit_opts);
        model = fit_model(nifti_image, sub_dir, opts.target_model, init_model, fit_opts);
        if ~isa(model, char(opts.target_model))
            error("%s holds a %s, not a %s.", fullfile(sub_dir, "model.mat"), class(model), opts.target_model);
        end
        if isempty(first_model)
            first_model = model;
        end

        for c = 1:nb_ch
            pending_feats = find(pending(c, :));
            if isempty(pending_feats)
                continue
            end

            % what stays the same across the chunks of centers
            if is_mean2mean
                ctx = load_mean2mean_fit(model, nifti_image, channel(c), radius);
            else
                ctx = load_canon_fit(model, nifti_image, channel(c), radius);
            end
            nb_centers_total = ctx.nb_centers_total;

            center_indices_c = nan(nb_centers_total, 1);
            coupling_sign_c = ones(1, nb_centers_total, 'int8');
            corr_full_c = nan(numel(pending_feats), nb_centers_total);
            corr_res_c = nan(numel(pending_feats), nb_centers_total);
            pval_c = nan(numel(pending_feats), nb_centers_total);
            z_c = nan(numel(pending_feats), nb_centers_total);
            nb_shifts_used_c = nan(1, numel(pending_feats));
            if opts.compare_parametric_z
                null_mean_c = nan(numel(pending_feats), nb_centers_total);
                null_sd_c = nan(numel(pending_feats), nb_centers_total);
                zparam_c = nan(numel(pending_feats), nb_centers_total);
                pvalparam_c = nan(numel(pending_feats), nb_centers_total);
            end

            npcstd_add = npcstd_on & arrayfun(@(f) ~ismember(sub_id, npcstd_subjects{c, f}), pending_feats);
            std_par = cell(1, numel(pending_feats));
            if any(npcstd_add)
                % npcstd first pass: median and spread of the z maps on fixed centers
                std_pos = npcstd_positions(nb_centers_total, opts.npcstd_n_centers);
                std_ci = nan(numel(std_pos), 1);
                std_z = cell(1, numel(pending_feats));
                std_z0 = cell(1, numel(pending_feats));
                for pf = find(npcstd_add)
                    std_z{pf} = zeros(numel(npc_draws{c, pending_feats(pf)}), numel(std_pos), 'single');
                    std_z0{pf} = nan(1, numel(std_pos));
                end
                for lo = 1:opts.chunk_size:numel(std_pos)
                    hi = min(lo + opts.chunk_size - 1, numel(std_pos));
                    fprintf("sub-%s ch=%s npcstd pre-pass, centers %d-%d of the %d that standardize the maps\n", ...
                        sub_id, channel(c), lo, hi, numel(std_pos));
                    if is_mean2mean
                        [std_ci(lo:hi), source_stats, target_stats] = extract_mean2mean(ctx, std_pos(lo:hi));
                    else
                        [std_ci(lo:hi), source_stats, target_stats] = extract_canvars(ctx, std_pos(lo:hi));
                    end
                    null_ctx = circshift_null_ctx(source_stats, target_stats, 'fft', true);
                    for pf = find(npcstd_add)
                        f = pending_feats(pf);
                        chunk_stats = circshift_null_pval(null_ctx, feat_full{c, f}, 'exact', opts.exact, ...
                            'n_shifts', opts.n_shifts, 'min_shift', min_shift_of(c, f), 'report_parametric_z', true, ...
                            'max_batch_bytes', opts.max_batch_bytes, 'draw_shifts', npc_draws{c, f}, 'return_draw_z', true);
                        std_z{pf}(:, lo:hi) = chunk_stats.draw_z;
                        std_z0{pf}(lo:hi) = chunk_stats.z_parametric;
                    end
                end
                clear null_ctx source_stats target_stats chunk_stats
                for pf = find(npcstd_add)
                    [loc, scale] = robust_location_scale(std_z{pf});
                    [loc0, scale0] = robust_location_scale(std_z0{pf});
                    std_par{pf} = struct('loc', loc, 'scale', scale, 'loc0', loc0, 'scale0', scale0, 'centers', std_ci);
                    std_z{pf} = [];
                end
                clear std_z std_z0
            end

            npc_add = npc_on & arrayfun(@(f) ~ismember(sub_id, npc_subjects{c, f}), pending_feats);
            acc = cell(1, numel(pending_feats));
            acc_ref = cell(1, numel(pending_feats));
            acc_in = cell(1, numel(pending_feats));
            acc_col = cell(1, numel(pending_feats));
            for pf = find(npc_add)
                f = pending_feats(pf);
                if npc_fresh(c, f)
                    acc_ref{pf} = ctx.center_indices;
                    acc{pf} = zeros(numel(npc_draws{c, f}), numel(acc_ref{pf}), 'single');
                else
                    s_acc = load(npc_state_file(root_dir, tag, feature(f), radius, channel(c)), 'acc', 'ref_centers');
                    acc{pf} = s_acc.acc;
                    acc_ref{pf} = s_acc.ref_centers;
                    clear s_acc
                end
                [acc_in{pf}, acc_col{pf}] = ismember(ctx.center_indices, acc_ref{pf});
            end
            acc_std = cell(1, numel(pending_feats));
            acc_std_ref = cell(1, numel(pending_feats));
            acc_std_in = cell(1, numel(pending_feats));
            acc_std_col = cell(1, numel(pending_feats));
            acc_std_meta = cell(1, numel(pending_feats));
            for pf = find(npcstd_add)
                f = pending_feats(pf);
                if npcstd_fresh(c, f)
                    acc_std_ref{pf} = ctx.center_indices;
                    acc_std{pf} = zeros(numel(npc_draws{c, f}), numel(acc_std_ref{pf}), 'single');
                    acc_std_meta{pf} = npcstd_empty_meta(numel(npc_draws{c, f}));
                else
                    s_acc = load(npcstd_state_file(root_dir, tag, feature(f), radius, channel(c)), 'acc', 'ref_centers', ...
                        'std_loc_obs', 'std_scale_obs', 'std_loc_draws', 'std_scale_draws', 'std_centers');
                    acc_std{pf} = s_acc.acc;
                    acc_std_ref{pf} = s_acc.ref_centers;
                    acc_std_meta{pf} = rmfield(s_acc, {'acc', 'ref_centers'});
                    clear s_acc
                end
                [acc_std_in{pf}, acc_std_col{pf}] = ismember(ctx.center_indices, acc_std_ref{pf});
            end
            if any(npc_add) || any(npcstd_add)
                fprintf("sub-%s ch=%s -- %d npc and %d npcstd accumulator(s) in memory, %.2f GB\n", ...
                    sub_id, channel(c), nnz(npc_add), nnz(npcstd_add), ...
                    (sum(cellfun(@numel, acc)) + sum(cellfun(@numel, acc_std))) * 4 / 1e9);
            end

            % centers in chunks, all the pending features on each chunk
            nb_chunks = ceil(nb_centers_total / opts.chunk_size);
            for cc = 1:nb_chunks
                lo = (cc - 1) * opts.chunk_size + 1;
                hi = min(cc * opts.chunk_size, nb_centers_total);
                fprintf("sub-%s ch=%s chunk %d/%d (centers %d-%d) -- %d feature(s) pending\n", ...
                    sub_id, channel(c), cc, nb_chunks, lo, hi, numel(pending_feats));
                positions = (lo:hi)';
                if is_mean2mean
                    [chunk_ci, source_stats, target_stats, chunk_sign] = extract_mean2mean(ctx, positions);
                    coupling_sign_c(lo:hi) = int8(chunk_sign);
                else
                    [chunk_ci, source_stats, target_stats] = extract_canvars(ctx, positions);
                end
                center_indices_c(lo:hi) = chunk_ci;

                null_ctx = circshift_null_ctx(source_stats, target_stats, 'fft', true);

                for pf = 1:numel(pending_feats)
                    f = pending_feats(pf);
                    draw_opts = {};
                    if npc_add(pf) || npcstd_add(pf)
                        draw_opts = {'draw_shifts', npc_draws{c, f}};
                    end
                    if npcstd_add(pf)
                        draw_opts = [draw_opts, {'draw_std_loc', std_par{pf}.loc, 'draw_std_scale', std_par{pf}.scale}];
                    end
                    chunk_stats = circshift_null_pval(null_ctx, feat_full{c, f}, ...
                        'exact', opts.exact, 'n_shifts', opts.n_shifts, 'min_shift', min_shift_of(c, f), ...
                        'report_parametric_z', opts.compare_parametric_z, 'max_batch_bytes', opts.max_batch_bytes, draw_opts{:});
                    if npc_add(pf)
                        in_c = acc_in{pf}(lo:hi);
                        cols = acc_col{pf}(lo:hi);
                        % add the Fisher terms of this subject to the accumulator
                        acc{pf}(:, cols(in_c)) = acc{pf}(:, cols(in_c)) + chunk_stats.fisher_terms(:, in_c);
                    end
                    if npcstd_add(pf)
                        in_c = acc_std_in{pf}(lo:hi);
                        cols = acc_std_col{pf}(lo:hi);
                        acc_std{pf}(:, cols(in_c)) = acc_std{pf}(:, cols(in_c)) + chunk_stats.fisher_terms_std(:, in_c);
                    end
                    corr_full_c(pf, lo:hi) = chunk_stats.corr_full;
                    corr_res_c(pf, lo:hi) = chunk_stats.corr_res_real;
                    pval_c(pf, lo:hi) = chunk_stats.pval;
                    z_c(pf, lo:hi) = chunk_stats.z;
                    nb_shifts_used_c(pf) = chunk_stats.n_shifts;
                    if opts.compare_parametric_z
                        null_mean_c(pf, lo:hi) = chunk_stats.null_mean;
                        null_sd_c(pf, lo:hi) = chunk_stats.null_sd;
                        zparam_c(pf, lo:hi) = chunk_stats.z_parametric;
                        pvalparam_c(pf, lo:hi) = chunk_stats.pval_parametric;
                    end
                end
            end

            for pf = 1:numel(pending_feats)
                f = pending_feats(pf);
                % save the stats of this subject
                center_indices = center_indices_c;
                corr_full = corr_full_c(pf, :);
                corr_res_real = corr_res_c(pf, :);
                pval = pval_c(pf, :);
                z = z_c(pf, :);
                min_shift_used = min_shift_of(c, f);
                n_shifts_used = nb_shifts_used_c(pf);
                save_vars = {'center_indices', 'corr_full', 'corr_res_real', 'pval', 'z', 'min_shift_used', 'n_shifts_used'};
                s_entry = struct('center_indices', center_indices_c, ...
                    'corr_full', corr_full_c(pf, :), 'corr_res_real', corr_res_c(pf, :), ...
                    'pval', pval_c(pf, :), 'z', z_c(pf, :), 'n_shifts_used', nb_shifts_used_c(pf));
                if opts.compare_parametric_z
                    null_mean = null_mean_c(pf, :);
                    null_sd = null_sd_c(pf, :);
                    z_parametric = zparam_c(pf, :);
                    pval_parametric = pvalparam_c(pf, :);
                    save_vars = [save_vars, {'null_mean', 'null_sd', 'z_parametric', 'pval_parametric'}];
                    s_entry.null_mean = null_mean_c(pf, :);
                    s_entry.null_sd = null_sd_c(pf, :);
                    s_entry.z_parametric = zparam_c(pf, :);
                    s_entry.pval_parametric = pvalparam_c(pf, :);
                end
                if is_mean2mean
                    coupling_sign = coupling_sign_c;
                    save_vars = [save_vars, {'coupling_sign'}];
                end
                save(stats_file_of(c, f), save_vars{:});
                subj_stats{c, f, sub_i} = s_entry;
            end

            for pf = find(npc_add)
                f = pending_feats(pf);
                npc_subjects{c, f} = [npc_subjects{c, f}, sub_id];
                save_npc_state(npc_state_file(root_dir, tag, feature(f), radius, channel(c)), ...
                    acc{pf}, acc_ref{pf}, npc_draws{c, f}, npc_subjects{c, f});
                npc_fresh(c, f) = false;
                acc{pf} = [];
            end
            for pf = find(npcstd_add)
                f = pending_feats(pf);
                npcstd_subjects{c, f} = [npcstd_subjects{c, f}, sub_id];
                meta = acc_std_meta{pf};
                meta.std_loc_obs(end + 1) = std_par{pf}.loc0;
                meta.std_scale_obs(end + 1) = std_par{pf}.scale0;
                meta.std_loc_draws(:, end + 1) = std_par{pf}.loc;
                meta.std_scale_draws(:, end + 1) = std_par{pf}.scale;
                meta.std_centers{end + 1} = std_par{pf}.centers;
                save_npcstd_state(npcstd_state_file(root_dir, tag, feature(f), radius, channel(c)), ...
                    acc_std{pf}, acc_std_ref{pf}, npc_draws{c, f}, npcstd_subjects{c, f}, meta, opts.npcstd_n_centers);
                npcstd_fresh(c, f) = false;
                acc_std{pf} = [];
            end
            clear acc acc_std
        end

        clear nifti_image ctx null_ctx source_stats target_stats chunk_stats
    end

    if isempty(first_model)
        error("no subject produced or had a cached model.mat -- nothing to aggregate.");
    end

    [info_nifti, ~, ~] = loadNiftiInfo(output_folder);

    for c = 1:nb_ch
        for f = 1:nb_feat
            if group_done(c, f)
                continue
            end
            ch = channel(c);
            feat = feature(f);

            % group level: centers present in every subject
            subj_stats_cf = squeeze(subj_stats(c, f, :));
            subj_center_indices = cellfun(@(s) s.center_indices(:), subj_stats_cf, 'UniformOutput', false);
            subj_corr_full = cellfun(@(s) s.corr_full(:)', subj_stats_cf, 'UniformOutput', false);
            subj_corr_res = cellfun(@(s) s.corr_res_real(:)', subj_stats_cf, 'UniformOutput', false);
            subj_z = cellfun(@(s) s.z(:)', subj_stats_cf, 'UniformOutput', false);
            nb_shifts_used_cf = subj_stats_cf{end}.n_shifts_used;

            common_centers = subj_center_indices{1};
            for sub_i = 2:nb_subj
                common_centers = intersect(common_centers, subj_center_indices{sub_i}, 'stable');
            end
            nb_common = numel(common_centers);
            fprintf("%s/%s -- %d common centers across %d subjects (smallest subject had %d).\n", ...
                feat, ch, nb_common, nb_subj, min(cellfun(@numel, subj_center_indices)));

            corr_full_all = nan(nb_subj, nb_common);
            corr_res_all = nan(nb_subj, nb_common);
            z_all = nan(nb_subj, nb_common);
            if opts.compare_parametric_z
                subj_zparam = cellfun(@(s) s.z_parametric(:)', subj_stats_cf, 'UniformOutput', false);
                subj_pvalparam = cellfun(@(s) s.pval_parametric(:)', subj_stats_cf, 'UniformOutput', false);
                zparam_all = nan(nb_subj, nb_common);
                pvalparam_all = nan(nb_subj, nb_common);
            end
            for sub_i = 1:nb_subj
                [~, pos] = ismember(common_centers, subj_center_indices{sub_i});
                corr_full_all(sub_i, :) = subj_corr_full{sub_i}(pos);
                corr_res_all(sub_i, :) = subj_corr_res{sub_i}(pos);
                z_all(sub_i, :) = subj_z{sub_i}(pos);
                if opts.compare_parametric_z
                    zparam_all(sub_i, :) = subj_zparam{sub_i}(pos);
                    pvalparam_all(sub_i, :) = subj_pvalparam{sub_i}(pos);
                end
            end

            model = first_model;

            Rcf = struct();
            Rcf.channel = ch;
            Rcf.feature = feat;
            Rcf.subjects = sublist;
            Rcf.center_indices = common_centers;
            Rcf.corr_full = corr_full_all;
            Rcf.corr_res_real = corr_res_all;
            Rcf.z = z_all;
            Rcf.min_shift = min_shift_of(c, f);
            Rcf.n_shifts = nb_shifts_used_cf;
            Rcf.exact = opts.exact;

            if opts.compare_parametric_z
                if npc_on
                    s_npc = load(npc_state_file(root_dir, tag, feat, radius, ch), 'acc', 'ref_centers', 'subjects', 'draws');
                    assert(isempty(setxor(s_npc.subjects, sublist)), "the npc accumulator of %s/%s holds subjects [%s], not this run's [%s].", ...
                        feat, ch, strjoin(s_npc.subjects, ", "), strjoin(sublist, ", "));
                    [in_ref, ref_col] = ismember(common_centers, s_npc.ref_centers);
                    assert(all(in_ref), "%d common center(s) of %s/%s are missing from its npc accumulator.", nnz(~in_ref), feat, ch);
                    X_null = s_npc.acc(:, ref_col);
                    npc_draws_used = s_npc.draws;
                    clear s_npc
                    % Fisher combination of the u-values over the subjects
                    X_obs = -2 * sum(log(pvalparam_all), 1);
                    [npc_group_root, npc_passing] = write_npc_group(X_obs, X_null, npc_draws_used, ...
                        output_folder, feat, radius, ch, suffix, common_centers, model, info_nifti, ...
                        zparam_all, pvalparam_all, corr_full_all, corr_res_all, sublist, 'tag', tag, 'u_rule', npc_u_rule());
                    clear X_null
                    n_passing_npc = numel(npc_passing);
                else
                    npc_group_root = "(skipped: opts.run_npc_variant=false)";
                    n_passing_npc = NaN;
                end

                if npcstd_on
                    s_std = load(npcstd_state_file(root_dir, tag, feat, radius, ch), 'acc', 'ref_centers', 'subjects', ...
                        'draws', 'std_loc_obs', 'std_scale_obs');
                    assert(isempty(setxor(s_std.subjects, sublist)), "the npcstd accumulator of %s/%s holds subjects [%s], not this run's [%s].", ...
                        feat, ch, strjoin(s_std.subjects, ", "), strjoin(sublist, ", "));
                    [~, std_order] = ismember(sublist, s_std.subjects);
                    loc0 = s_std.std_loc_obs(std_order);
                    scale0 = s_std.std_scale_obs(std_order);
                    [in_ref, ref_col] = ismember(common_centers, s_std.ref_centers);
                    assert(all(in_ref), "%d common center(s) of %s/%s are missing from its npcstd accumulator.", nnz(~in_ref), feat, ch);
                    X_null = s_std.acc(:, ref_col);
                    npcstd_draws_used = s_std.draws;
                    clear s_std
                    % z of each subject standardized with the median and spread of its own map
                    zstd_all = (zparam_all - loc0(:)) ./ scale0(:);
                    ustd_all = max(normcdf(-zstd_all), realmin);
                    [npcstd_group_root_cf, npcstd_passing] = write_npc_group( ...
                        -2 * sum(log(ustd_all), 1), X_null, npcstd_draws_used, output_folder, feat, radius, ch, suffix, ...
                        common_centers, model, info_nifti, zstd_all, ustd_all, corr_full_all, corr_res_all, sublist, ...
                        'tag', tag, 'u_rule', npcstd_u_rule(opts.npcstd_n_centers), 'variant', "npcstd", ...
                        'group_root', npcstd_group_root(output_folder, tag, feat, radius, ch), ...
                        'extra', struct('subjects', sublist, 'std_loc_obs', loc0(:)', 'std_scale_obs', scale0(:)', ...
                        'std_n_centers', opts.npcstd_n_centers));
                    clear X_null
                    fprintf("%s rad=%g ch=%s -- passing centers: npcstd=%d (npc=%d)\n", ...
                        feat, radius, ch, numel(npcstd_passing), n_passing_npc);
                end

                Rcf.z_parametric = zparam_all;
                Rcf.n_passing_npc = n_passing_npc;

                fprintf("%s rad=%g ch=%s -- passing centers: npc=%d\n", ...
                    feat, radius, ch, n_passing_npc);
            else
                Rcf.z_parametric = [];
                Rcf.n_passing_npc = NaN;
            end

            stats_out_file = group_stats_file(output_folder, feat, radius, ch, suffix, tag);
            save(stats_out_file, '-struct', 'Rcf');

            fprintf("%s rad=%g ch=%s -- %d subjects, %d common centers, mean z=%.3f\n", ...
                feat, radius, ch, nb_subj, nb_common, mean(z_all, 'all', 'omitnan'));
            if opts.compare_parametric_z
                fprintf("%s rad=%g ch=%s -- npc group_root: %s\n", ...
                    feat, radius, ch, npc_group_root);
                if npcstd_on
                    fprintf("%s rad=%g ch=%s -- npcstd group_root: %s\n", ...
                        feat, radius, ch, npcstd_group_root_cf);
                end
            end

            R(c, f) = Rcf;
        end
    end
end

function f = group_stats_file(output_folder, feat, radius, ch, suffix, tag)
    f = fullfile(output_folder, "wscv", "group", ...
        sprintf("temporal_null_firstlevel%s_stats_%s_rad%d_ch_%s", tag, feat, radius, ch) + suffix + ".mat");
end

function done = group_is_done(output_folder, feat, radius, ch, suffix, opts, stats_out_file, r_fields, tag, sublist)
% true when the group results were made with the same subjects and rules
    group_dir = fullfile(output_folder, "wscv", "group");
    files = stats_out_file;
    variants = strings(1, 0);
    if opts.compare_parametric_z && opts.run_npc_variant
        variants(end + 1) = "npc";
    end
    for v = variants
        files(end + 1) = fullfile(group_dir, sprintf("temporal_null_firstlevel%s_%s_%s_rad%d_ch_%s", tag, v, feat, radius, ch), ...
            "passing_centers.mat");
    end
    done = all(isfile(files));
    if done
        w = whos('-file', stats_out_file);
        done = isempty(setxor(string({w.name}), string(r_fields)));
    end
    if done && ismember("npc", variants)
        npc_stats_file = fullfile(group_dir, sprintf("temporal_null_firstlevel%s_npc_%s_rad%d_ch_%s", tag, feat, radius, ch), ...
            "npc_stats" + suffix + ".mat");
        done = isfile(npc_stats_file) && ismember('u_rule', who('-file', npc_stats_file));
        if done
            s = load(npc_stats_file, 'u_rule');
            done = s.u_rule == npc_u_rule();
        end
    end
    if done
        s = load(stats_out_file, 'subjects');
        done = isempty(setxor(string(s.subjects), sublist));
    end
    if done && opts.compare_parametric_z && opts.run_npcstd_variant
        std_root = npcstd_group_root(output_folder, tag, feat, radius, ch);
        npcstd_stats_file = fullfile(std_root, "npc_stats" + suffix + ".mat");
        done = isfile(fullfile(std_root, "passing_centers.mat")) && isfile(npcstd_stats_file);
        if done
            s = load(npcstd_stats_file, 'u_rule', 'subjects');
            done = isfield(s, 'u_rule') && isfield(s, 'subjects') && s.u_rule == npcstd_u_rule(opts.npcstd_n_centers) ...
                && isempty(setxor(string(s.subjects), sublist));
        end
    end
end

function f = npc_state_file(root_dir, tag, feat, radius, ch)
    f = fullfile(root_dir, sprintf("npc%s_%s_rad%d_ch_%s.mat", tag, feat, radius, ch));
end

function save_npc_state(file, acc, ref_centers, draws, subjects)
    u_rule = npc_u_rule();
    tmp_file = file + ".tmp.mat";
    save(tmp_file, 'acc', 'ref_centers', 'draws', 'subjects', 'u_rule', '-v7.3', '-nocompression');
    movefile(tmp_file, file, 'f');
end

function r = npc_u_rule()
% how the lags become u-values, stored with the accumulators
    r = "per_lag";
end

function r = npcstd_u_rule(nb_centers)
    r = npc_u_rule() + "+std_mad_n" + nb_centers;
end

function f = npcstd_state_file(root_dir, tag, feat, radius, ch)
    f = fullfile(root_dir, sprintf("npcstd%s_%s_rad%d_ch_%s.mat", tag, feat, radius, ch));
end

function d = npcstd_group_root(output_folder, tag, feat, radius, ch)
    d = fullfile(output_folder, "wscv", "group_npcstd", ...
        sprintf("temporal_null_firstlevel%s_npcstd_%s_rad%d_ch_%s", tag, feat, radius, ch));
end

function pos = npcstd_positions(nb_centers, nb_ref)
% fixed random subset of the centers that standardize the maps
    if nb_centers <= nb_ref
        pos = (1:nb_centers)';
    else
        pos = sort(randperm(RandStream('mt19937ar', 'Seed', 0), nb_centers, nb_ref))';
    end
end

function [loc, scale] = robust_location_scale(z)
% median and 1.4826 * MAD of each row
    z = double(z);
    loc = median(z, 2, 'omitnan');
    scale = 1.4826 * median(abs(z - loc), 2, 'omitnan');
    if any(~(scale > 0))
        error("a map with no spread (MAD 0 or NaN) cannot be standardized.");
    end
end

function meta = npcstd_empty_meta(nb_draws)
    meta = struct('std_loc_obs', zeros(1, 0), 'std_scale_obs', zeros(1, 0), 'std_loc_draws', zeros(nb_draws, 0), ...
        'std_scale_draws', zeros(nb_draws, 0), 'std_centers', {cell(1, 0)});
end

function save_npcstd_state(file, acc, ref_centers, draws, subjects, meta, nb_centers)
    u_rule = npcstd_u_rule(nb_centers);
    std_loc_obs = meta.std_loc_obs;
    std_scale_obs = meta.std_scale_obs;
    std_loc_draws = meta.std_loc_draws;
    std_scale_draws = meta.std_scale_draws;
    std_centers = meta.std_centers;
    tmp_file = file + ".tmp.mat";
    save(tmp_file, 'acc', 'ref_centers', 'draws', 'subjects', 'u_rule', 'std_loc_obs', 'std_scale_obs', ...
        'std_loc_draws', 'std_scale_draws', 'std_centers', '-v7.3', '-nocompression');
    movefile(tmp_file, file, 'f');
end
