function mat_file = validate_null_shape(output_folder, radius, channel, feature, opts)
% keeps the whole circular shift null of a sample of (subject, center) pairs,
% for calibrating the group test (calib_exhaustive); needs the subjects images
% saves all_null_raw {1 x subjects} of [lags x centers], returns the file path
arguments
    output_folder (1,1) string
    radius (1,1) double
    channel (1,1) string {mustBeMember(channel, ["left", "right"])}
    feature (1,1) string
    opts.subjects string = string([])
    opts.n_subjects_sample (1,1) double = 4
    opts.n_centers_sample (1,1) double = 200
    opts.center_selection (1,1) string {mustBeMember(opts.center_selection, ["stratified_by_z", "random"])} = "stratified_by_z"
    opts.n_strata (1,1) double = 5
    opts.top_stratum_oversample (1,1) double = 2
    opts.out_subdir (1,1) string = ""
    opts.null_type (1,1) string {mustBeMember(opts.null_type, "circshift")} = "circshift"
    opts.min_shift (1,1) double = 0
    opts.min_shift_acf_threshold (1,1) double = 0.1
    opts.min_shift_floor (1,1) double = 20
    opts.target_model string = string([])
    opts.suffix_results = []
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
    end

    feature_names = string(params.feature_names);
    feat_idx = find(feature_names == feature, 1);
    if isempty(feat_idx)
        error("feature '%s' not among this run's feature_names = [%s]", ...
            feature, strjoin(feature_names, ", "));
    end
    ch_idx = 1 + (channel == "right");
    feat_full = single(params.feature_regressors{feat_idx}(:, :, ch_idx));

    tag = null_tag(opts.null_type);
    if opts.out_subdir == ""
        opts.out_subdir = "null_shape_validation" + tag;
    end
    if opts.min_shift == 0
        min_shift = min_shift_from_acf(feat_full(:, 1), opts.min_shift_acf_threshold, opts.min_shift_floor);
        fprintf("auto min_shift for '%s'/%s = %d TR\n", feature, channel, min_shift);
    else
        min_shift = opts.min_shift;
    end

    root_dir = fullfile(output_folder, "wscv", "temporal_null_firstlevel");
    if ~isfolder(root_dir)
        error("%s not found -- temporal_null_firstlevel.m must have been run (at least bootstrapped) in this output_folder first.", root_dir);
    end

    [~, paths_nifti, sublist_all] = loadNiftiInfo("");
    sublist_all = string(sublist_all);
    if isempty(opts.subjects)
        % same subjects as the first level run, if there is one
        sub_dirs = dir(fullfile(root_dir, "sub-*"));
        if ~isempty(sub_dirs)
            available = extractAfter(string({sub_dirs.name}), strlength("sub-"));
            sublist = available(1:min(opts.n_subjects_sample, numel(available)));
        else
            sublist = sublist_all(1:min(opts.n_subjects_sample, numel(sublist_all)));
        end
    else
        sublist = opts.subjects(:)';
    end
    nb_subj = numel(sublist);

    stats_file = fullfile(output_folder, "wscv", "group", ...
        sprintf("temporal_null_firstlevel%s_stats_%s_rad%d_ch_%s", tag, feature, radius, channel) + suffix + ".mat");
    % centers
    center_pool = [];
    rank_z_pool = [];
    if opts.center_selection == "stratified_by_z" && isfile(stats_file)
        s = load(stats_file, 'center_indices', 'z');
        center_pool = s.center_indices(:);
        rank_z_pool = mean(s.z, 1, 'omitnan')';
    elseif opts.center_selection == "stratified_by_z"
        warning("no completed temporal_null_firstlevel run found at %s -- falling back to random center selection.", stats_file);
    end

    if ~isempty(center_pool)
        edges = quantile(rank_z_pool, linspace(0, 1, opts.n_strata + 1));
        edges(end) = edges(end) + eps;
        [~, ~, bin] = histcounts(rank_z_pool, edges);
        base_per_stratum = floor(opts.n_centers_sample / (opts.n_strata - 1 + opts.top_stratum_oversample));
        nb_per_stratum = repmat(base_per_stratum, 1, opts.n_strata);
        nb_per_stratum(end) = round(base_per_stratum * opts.top_stratum_oversample);
        sampled_positions = [];
        for st = 1:opts.n_strata
            pool = find(bin == st);
            nb_take = min(nb_per_stratum(st), numel(pool));
            if nb_take > 0
                sampled_positions = [sampled_positions; pool(randperm(numel(pool), nb_take))];
            end
        end
        sample_centers = center_pool(sampled_positions);
        fprintf("stratified sample of %d centers by cached rank-z (top stratum oversampled %gx).\n", ...
            numel(sample_centers), opts.top_stratum_oversample);
    else
        sample_centers = [];
    end

    fit_opts = struct('changed_features', params.changed_features, 'update_params', 0);

    all_null_raw = cell(1, nb_subj);
    all_centers_used = [];

    for sub_i = 1:nb_subj
        sub_id = sublist(sub_i);
        sub_dir = fullfile(root_dir, "sub-" + sub_id);
        model_file = fullfile(sub_dir, "model.mat");

        % use the cached model of the subject, fit one if there is none
        if isfile(model_file)
            s = load(model_file, 'model');
            model = s.model;
            path_idx = find(sublist_all == sub_id, 1);
            nifti_image = single(niftiread(paths_nifti{path_idx}));
            nifti_image = zscore_inplace(nifti_image);
        else
            if ~exist(sub_dir, 'dir')
                mkdir(sub_dir);
            end
            path_idx = find(sublist_all == sub_id, 1);
            fprintf("sub-%s has no cached model -- fitting fresh.\n", sub_id);
            nifti_image = single(niftiread(paths_nifti{path_idx}));
            nifti_image = zscore_inplace(nifti_image);
            init_model = init_params4model(sub_dir, params, masks, fit_opts);
            model = fit_model(nifti_image, sub_dir, opts.target_model, init_model, fit_opts);
        end

        ctx = load_canon_fit(model, nifti_image, channel, radius);

        if isempty(sample_centers)
            nb_take = min(opts.n_centers_sample, ctx.nb_centers_total);
            positions = randperm(ctx.nb_centers_total, nb_take)';
        else
            [is_member, positions] = ismember(sample_centers, ctx.center_indices);
            positions = positions(is_member);
        end
        positions = unique(positions, 'stable');

        [chunk_ci, source_stats, target_stats] = extract_canvars(ctx, positions);
        null_ctx = circshift_null_ctx(source_stats, target_stats);
        chunk_stats = circshift_null_pval(null_ctx, feat_full, ...
            'exact', true, 'min_shift', min_shift, 'report_parametric_z', true, 'retain_full_null', true);

        null_raw = chunk_stats.corr_null_full;
        all_null_raw{sub_i} = null_raw;
        all_centers_used = chunk_ci;

        clear nifti_image ctx null_ctx
    end

    out_dir = fullfile(output_folder, "wscv", opts.out_subdir);
    if ~exist(out_dir, 'dir')
        mkdir(out_dir);
    end
    mat_file = fullfile(out_dir, sprintf("validate_null_shape_%s_rad%d_ch_%s.mat", feature, radius, channel));
    % row r of every null is the same lag for all subjects (synchronized draws)
    null_lags = (min_shift:size(feat_full, 1) - min_shift)';
    null_min_shift = min_shift;
    null_T = size(feat_full, 1);
    save(mat_file, 'all_null_raw', 'all_centers_used', 'sublist', 'null_lags', 'null_min_shift', 'null_T');
end
