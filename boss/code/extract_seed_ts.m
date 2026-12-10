function seed_dir = extract_seed_ts(results_folders, opts)
% seed voxel time series of every participant, one image read at a time
% seeds: roi1 masks of the results folders within the common mask
% writes seeds.mat and <sub>_seed_timeseries.mat into opts.out_dir
arguments
    results_folders (1,:) string
    opts.seed_names (1,:) string = strings(1, 0)
    opts.out_dir (1,1) string = ""
    opts.deriv_path (1,1) string = ""
    opts.file_pattern (1,1) string = ""
    opts.common_mask_file (1,1) string = ""
end

    addpath('../');
    constants();
    global data_path deriv_path file_pattern commonmask_path res_path pkg_folder;
    addpath(fullfile(pkg_folder, 'code', 'utils'));
    if strlength(opts.out_dir) == 0
        opts.out_dir = string(fullfile(data_path, 'voxel_qc', 'seeds'));
    end
    if strlength(opts.deriv_path) == 0
        opts.deriv_path = string(deriv_path);
    end
    if strlength(opts.file_pattern) == 0
        opts.file_pattern = string(file_pattern);
    end
    if strlength(opts.common_mask_file) == 0
        opts.common_mask_file = string(commonmask_path);
    end
    if ~isempty(opts.seed_names) && numel(opts.seed_names) ~= numel(results_folders)
        error("%d seed names for %d results folders.", numel(opts.seed_names), ...
            numel(results_folders));
    end
    seed_dir = opts.out_dir;
    if ~isfolder(seed_dir)
        mkdir(seed_dir);
    end

    S = load(opts.common_mask_file, 'common_mask');
    common = S.common_mask ~= 0;
    grid_size = size(common);

    seeds = struct('name', {}, 'hemisphere', {}, 'channel', {}, 'label_id', {}, 'indices', {}, 'source_folder', {});
    channels = ["right", "left"];
    for f = 1:numel(results_folders)
        folder = results_folders(f);
        if ~isfolder(folder)
            folder = string(fullfile(res_path, folder));
        end
        if ~isfile(fullfile(folder, "masks.mat"))
            error("no masks.mat in %s.", folder);
        end
        M = load(fullfile(folder, "masks.mat"), 'masks');
        [~, base, ext] = fileparts(folder);
        base = base + ext;
        if ~isempty(opts.seed_names)
            name = opts.seed_names(f);
        else
            % seed name from the folder name
            tok = regexp(base, '_([^_]+)_WSCV', 'tokens', 'once');
            name = string(base);
            if ~isempty(tok)
                name = string(tok{1});
            end
        end
        to_world = voxel_to_world(folder, data_path);
        for c = 1:numel(M.masks.roi1_mask)
            idx = find((M.masks.roi1_mask{c} ~= 0) & common);
            if isempty(idx)
                error("seed %d of %s has no voxel in the common mask.", c, folder);
            end
            if any(arrayfun(@(s) isequal(s.indices, idx), seeds))
                continue
            end
            [i, j, k] = ind2sub(grid_size, idx);
            centroid = to_world * [mean(i) - 1; mean(j) - 1; mean(k) - 1; 1];
            hemisphere = "R";
            if centroid(1) < 0
                hemisphere = "L";
            end
            label_id = M.masks.roi1_label_id;
            if iscell(label_id)
                label_id = label_id{c};
            end
            seeds(end + 1) = struct('name', name + " " + hemisphere, 'hemisphere', hemisphere, ...
                'channel', channels(min(c, 2)), 'label_id', double(label_id), 'indices', idx, ...
                'source_folder', folder);
        end
    end
    % same name in different folders: tell them apart by the folder
    names = [seeds.name];
    for i = 1:numel(seeds)
        if nnz(names == names(i)) > 1
            [~, base, ext] = fileparts(seeds(i).source_folder);
            seeds(i).name = names(i) + " (" + base + ext + ")";
        end
    end
    seed_indices = {seeds.indices};
    fprintf("%d seeds: %s\n", numel(seeds), strjoin(arrayfun(@(s) sprintf("%s (%d vox)", ...
        s.name, numel(s.indices)), seeds), ", "));

    [paths_nifti, sublist] = get_nifti_paths(char(opts.deriv_path), char(opts.file_pattern));
    if isempty(paths_nifti)
        error("no %s under %s.", opts.file_pattern, opts.deriv_path);
    end
    subjects = string(sublist(:))';
    save(fullfile(seed_dir, "seeds.mat"), 'seeds', 'subjects', 'grid_size', '-v7');

    t_start = tic;
    for s = 1:numel(subjects)
        file = fullfile(seed_dir, subjects(s) + "_seed_timeseries.mat");
        if isfile(file)
            cached = load(file, 'seed_indices');
            if isequal(cached.seed_indices, seed_indices)
                continue
            end
        end
        fprintf("%s (%d/%d) -- reading %s [%s elapsed]\n", subjects(s), s, numel(subjects), ...
            paths_nifti{s}, string(duration(0, 0, toc(t_start))));
        nifti_image = niftiread(paths_nifti{s});
        if ~isequal(size(nifti_image, 1:3), grid_size)
            error("%s is %s, the common mask %s.", paths_nifti{s}, ...
                mat2str(size(nifti_image, 1:3)), mat2str(grid_size));
        end
        n_timepoints = size(nifti_image, 4);
        data2D = reshape(nifti_image, [], n_timepoints);
        clear nifti_image
        series = cellfun(@(ix) single(data2D(ix, :)'), seed_indices, 'UniformOutput', false);
        clear data2D
        source = string(paths_nifti{s});
        save(file, 'series', 'seed_indices', 'n_timepoints', 'source', '-v7');
    end
    fprintf("%d participants -> %s\n", numel(subjects), seed_dir);
end

function to_world = voxel_to_world(folder, data_path)
% voxel (0 based) to mm map [3 x 4], from masks.nii.gz or nifti_info
    if isfile(fullfile(folder, "masks.nii.gz"))
        info = niftiinfo(fullfile(folder, "masks.nii.gz"));
    else
        info = getfield(load(fullfile(data_path, 'nifti_info.mat'), 'info_nifti'), 'info_nifti');
    end
    if isprop(info.Transform, 'A')
        to_world = info.Transform.A(1:3, :);
    else
        to_world = info.Transform.T(:, 1:3)';
    end
end
