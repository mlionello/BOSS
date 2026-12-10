function qc_folder = mask_remove_vxoutliers(opts)
% outlier voxel masks of every participant over the common mask
% criterion fdr | range | sd | robust_z; the metrics are cached per participant
arguments
    opts.criterion (1,1) string {mustBeMember(opts.criterion, ["fdr", "range", "sd", "robust_z"])} = "fdr"
    opts.threshold (1,1) double = NaN
    opts.qc_folder (1,1) string = ""
    opts.deriv_path (1,1) string = ""
    opts.file_pattern (1,1) string = ""
    opts.common_mask_file (1,1) string = ""
    opts.chunk_size (1,1) double {mustBeInteger, mustBePositive} = 10000
end

    addpath('../');
    constants();
    global data_path deriv_path file_pattern commonmask_path pkg_folder;
    addpath(fullfile(pkg_folder, 'code', 'utils'));

    default_threshold = struct('fdr', 0.05, 'range', 20, 'sd', 2.5, 'robust_z', 3);
    if isnan(opts.threshold)
        opts.threshold = default_threshold.(opts.criterion);
    end
    qc_folder = opts.qc_folder;
    if strlength(qc_folder) == 0
        qc_folder = string(fullfile(data_path, 'voxel_qc'));
    end
    own_data = strlength(opts.deriv_path) > 0;
    if ~own_data
        opts.deriv_path = string(deriv_path);
    end
    if strlength(opts.file_pattern) == 0
        opts.file_pattern = string(file_pattern);
    end
    if strlength(opts.common_mask_file) == 0
        opts.common_mask_file = string(commonmask_path);
    end
    metrics_file = fullfile(qc_folder, "voxel_qc_metrics.mat");

    [paths_nifti, sublist] = get_nifti_paths(char(opts.deriv_path), char(opts.file_pattern));
    if isempty(paths_nifti)
        if ~isfile(metrics_file)
            error("no %s under %s, and no %s.", opts.file_pattern, ...
                opts.deriv_path, metrics_file);
        end
        fprintf("no images under %s -- applying the criterion to %s\n", opts.deriv_path, ...
            metrics_file);
        S = load(metrics_file, 'metrics', 'subjects', 'mask_indices', 'grid_size');
        [metrics, subjects, mask_indices, grid_size] = deal(S.metrics, S.subjects, S.mask_indices, S.grid_size);
        info_nifti = cached_header(metrics_file, fullfile(data_path, 'nifti_info.mat'), grid_size);
    else
        [metrics, subjects, mask_indices, grid_size, n_timepoints] = compute_metrics(paths_nifti, sublist, ...
            opts.common_mask_file, qc_folder, opts.chunk_size);
        % 3D header, the cached one for the pipeline data (niftiinfo is slow)
        info_file = fullfile(data_path, 'nifti_info.mat');
        if ~own_data && isfile(info_file)
            info_nifti = getfield(load(info_file, 'info_nifti'), 'info_nifti');
        else
            info_nifti = niftiinfo(paths_nifti{1});
        end
        info_nifti.ImageSize = grid_size;
        info_nifti.PixelDimensions = info_nifti.PixelDimensions(1:3);
        save(metrics_file, 'metrics', 'subjects', 'mask_indices', 'grid_size', 'n_timepoints', 'info_nifti', '-v7');
    end
    [nb_vox, nb_subj] = size(metrics.sd);

    criterion = opts.criterion;
    threshold = opts.threshold;
    switch criterion
        case "fdr"
        % null of log(sd) from the median and MAD over the mask, then BH
            log_sd = log(max(double(metrics.sd), realmin));
            centre = median(log_sd, 1);
            spread = 1.4826 * median(abs(log_sd - centre), 1);
            p = 0.5 * erfc((log_sd - centre) ./ spread / sqrt(2));
            flags = false(nb_vox, nb_subj);
            for sub_i = 1:nb_subj
                flags(:, sub_i) = bh_reject(p(:, sub_i), threshold);
            end
        case "range"
            flags = metrics.range > threshold;
        case "sd"
            flags = metrics.sd > threshold;
        case "robust_z"
            log_mad = log(max(double(metrics.mad_sd), realmin));
            centre = median(log_mad, 1);
            spread = 1.4826 * median(abs(log_mad - centre), 1);
            flags = (log_mad - centre) ./ spread > threshold;
    end

    tag_dir = fullfile(qc_folder, criterion + sprintf("%g", threshold));
    if ~isfolder(tag_dir)
        mkdir(tag_dir);
    end
    for sub_i = 1:nb_subj
        write_vx_map(single(flags(:, sub_i)), mask_indices, grid_size, info_nifti, ...
            fullfile(tag_dir, subjects(sub_i) + "_outlier_mask"));
    end
    outlier_count = sum(flags, 2);
    write_vx_map(single(outlier_count), mask_indices, grid_size, info_nifti, fullfile(tag_dir, "outlier_count"));
    save(fullfile(tag_dir, "outlier_flags.mat"), 'flags', 'subjects', 'mask_indices', 'grid_size', 'criterion', ...
        'threshold', 'info_nifti', '-v7');

    pct = 100 * mean(flags, 1);
    fprintf(['%s %g -- %d participants x %d voxels; flagged per participant: median %.1f%% ' ...
        '(%.1f-%.1f%%); flagged in >= 1 / >= 2 participants: %.1f%% / %.1f%% of the mask -> %s\n'], ...
        criterion, threshold, nb_subj, nb_vox, median(pct), min(pct), max(pct), 100 * mean(outlier_count >= 1), ...
        100 * mean(outlier_count >= 2), tag_dir);
end

function [metrics, subjects, mask_indices, grid_size, n_timepoints] = compute_metrics(paths_nifti, sublist, ...
        common_mask_file, qc_folder, chunk_size)
        % metrics of every participant over the common mask, cached per file
    S = load(common_mask_file, 'common_mask');
    grid_size = size(S.common_mask);
    mask_indices = find(S.common_mask);
    nb_vox = numel(mask_indices);
    nb_subj = numel(paths_nifti);
    subjects = string(sublist(:))';
    subj_dir = fullfile(qc_folder, "subjects");
    if ~isfolder(subj_dir)
        mkdir(subj_dir);
    end
    metric_names = ["range", "sd", "mad_sd", "peak_z"];
    t_start = tic;
    for sub_i = 1:nb_subj
        cache = fullfile(subj_dir, subjects(sub_i) + "_voxel_qc.mat");
        if isfile(cache)
            continue
        end
        fprintf("%s (%d/%d) -- reading %s [%s elapsed]\n", subjects(sub_i), sub_i, nb_subj, ...
            paths_nifti{sub_i}, string(duration(0, 0, toc(t_start))));
        nifti_image = niftiread(paths_nifti{sub_i});
        if ~isequal(size(nifti_image, 1:3), grid_size)
            error("%s is %s, the common mask %s.", paths_nifti{sub_i}, ...
                mat2str(size(nifti_image, 1:3)), mat2str(grid_size));
        end
        nb_t = size(nifti_image, 4);
        series = reshape(nifti_image, [], nb_t);
        clear nifti_image
        series = series(mask_indices, :);
        m = series_metrics(series, chunk_size);
        clear series
        m.n_timepoints = nb_t;
        m.mask_indices = mask_indices;
        m.source = string(paths_nifti{sub_i});
        save(cache, '-struct', 'm', '-v7');
    end

    metrics = struct();
    for name = metric_names
        metrics.(name) = zeros(nb_vox, nb_subj, 'single');
    end
    n_timepoints = zeros(1, nb_subj);
    for sub_i = 1:nb_subj
        cache = fullfile(subj_dir, subjects(sub_i) + "_voxel_qc.mat");
        c = load(cache);
        if ~isequal(c.mask_indices, mask_indices)
            error("%s was computed on another common mask -- delete it to recompute.", cache);
        end
        for name = metric_names
            metrics.(name)(:, sub_i) = c.(name);
        end
        n_timepoints(sub_i) = c.n_timepoints;
    end
end

function info_nifti = cached_header(metrics_file, info_file, grid_size)
% header saved with the metrics, else the cached one if it is on the same grid
    if ismember('info_nifti', who('-file', metrics_file))
        info_nifti = getfield(load(metrics_file, 'info_nifti'), 'info_nifti');
        return
    end
    if isfile(info_file)
        info_nifti = getfield(load(info_file, 'info_nifti'), 'info_nifti');
        if isequal(info_nifti.ImageSize(1:3), grid_size)
            info_nifti.ImageSize = grid_size;
            info_nifti.PixelDimensions = info_nifti.PixelDimensions(1:3);
            return
        end
    end
    error("no NIfTI header for the %s grid: %s has none and %s is missing or " + ...
        "on another grid.", mat2str(grid_size), metrics_file, info_file);
end

function reject = bh_reject(p, q)
% Benjamini-Hochberg: true for the p-values rejected at false discovery rate q
    n = numel(p);
    sorted = sort(p);
    last = find(sorted <= q * (1:n)' / n, 1, 'last');
    reject = false(size(p));
    if ~isempty(last)
        reject = p <= sorted(last);
    end
end

function m = series_metrics(series, chunk_size)
% series [voxels x T] -> range, sd, mad_sd and peak_z of each voxel
    nb_vox = size(series, 1);
    m = struct('range', zeros(nb_vox, 1, 'single'), 'sd', zeros(nb_vox, 1, 'single'), ...
        'mad_sd', zeros(nb_vox, 1, 'single'), 'peak_z', zeros(nb_vox, 1, 'single'));
    for lo = 1:chunk_size:nb_vox
        hi = min(lo + chunk_size - 1, nb_vox);
        x = double(series(lo:hi, :));
        dev = abs(x - median(x, 2));
        mad_sd = 1.4826 * median(dev, 2);
        peak_z = max(dev, [], 2) ./ mad_sd;
        peak_z(mad_sd == 0) = NaN;
        m.range(lo:hi) = max(x, [], 2) - min(x, [], 2);
        m.sd(lo:hi) = std(x, 0, 2);
        m.mad_sd(lo:hi) = mad_sd;
        m.peak_z(lo:hi) = peak_z;
    end
end
