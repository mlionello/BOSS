function T = seed_family_interaction(folder_x, folder_y, opts)
% is the difference between two families larger for seed x than for seed y?
% sign flip test of d = (z_A - z_B) of x minus that of y, max |t| over the centers
% folder_y = "" is the same folder
arguments
    folder_x (1,1) string
    folder_y (1,1) string = ""
    opts.channel_pairs (:,2) string = strings(0, 2)
    opts.families (1,:) string = strings(1, 0)
    opts.pairs (:,2) string = strings(0, 2)
    opts.radius (1,1) double = 1
    opts.variants (1,:) string {mustBeMember(opts.variants, ["z", "zstd"])} = ["z", "zstd"]
    opts.masks (1,:) string = "none"
    opts.null_type (1,1) string {mustBeMember(opts.null_type, "circshift")} = "circshift"
    opts.suffix_results = []
    opts.alpha (1,1) double = 0.05
    opts.nb_signflip (1,1) double {mustBeInteger, mustBePositive} = 10000
    opts.rng_seed (1,1) double = 0
    opts.qc_folder (1,1) string = ""
    opts.group_q (1,1) double {mustBePositive} = 0.05
    opts.common_mask_file (1,1) string = ""
    opts.info_nifti_file (1,1) string = ""
    opts.write_nifti (1,1) logical = true
    opts.out_root (1,1) string = ""
end

    addpath('../');
    constants();
    global res_path data_path commonmask_path pkg_folder;
    addpath(fullfile(pkg_folder, 'code'), fullfile(pkg_folder, 'code', 'utils'), fullfile(pkg_folder, 'code', 'core'), ...
        fullfile(pkg_folder, 'code', 'searchlight'));
    if strlength(folder_y) == 0
        folder_y = folder_x;
    end
    folders = [resolve_folder(folder_x, res_path), resolve_folder(folder_y, res_path)];
    same_folder = folders(1) == folders(2);
    if strlength(opts.qc_folder) == 0
        opts.qc_folder = string(fullfile(data_path, 'voxel_qc'));
    end
    tag = null_tag(opts.null_type);
    suffix = getSuffix(opts.suffix_results);
    radius = opts.radius;
    out_root = opts.out_root;
    if strlength(out_root) == 0
        out_root = fullfile(folders(1), "wscv", "group_interactions" + tag);
    end

    params_x = getfield(load(fullfile(folders(1), "params.mat"), 'params'), 'params');
    params_y = getfield(load(fullfile(folders(2), "params.mat"), 'params'), 'params');
    if isfield(params_x, 'target_model') && isfield(params_y, 'target_model') && ...
            string(params_x.target_model) ~= string(params_y.target_model)
        error("%s (%s) and %s (%s) come from different target models.", folders(1), string(params_x.target_model), ...
            folders(2), string(params_y.target_model));
    end

    channel_pairs = opts.channel_pairs;
    if isempty(channel_pairs)
        if same_folder
            channel_pairs = ["right", "left"];
        else
            channel_pairs = ["right", "right"; "left", "left"];
        end
    end
    if ~all(ismember(channel_pairs(:), ["left", "right"]))
        error("channels must be ""left"" or ""right"".");
    end
    if same_folder && any(channel_pairs(:, 1) == channel_pairs(:, 2))
        error("a seed cannot be compared with itself.");
    end

    families_x = reshape(string(params_x.feature_names), 1, []);
    families_y = reshape(string(params_y.feature_names), 1, []);
    pairs = opts.pairs;
    if isempty(pairs)
        families = opts.families;
        if isempty(families)
            families = families_x(ismember(families_x, families_y));
            has_stats = true(size(families));
            for cp = 1:size(channel_pairs, 1)
                for side = 1:2
                    has_stats = has_stats & arrayfun(@(f) isfile(fullfile(folders(side), "wscv", "group", ...
                        sprintf("temporal_null_firstlevel%s_stats_%s_rad%d_ch_%s", tag, f, radius, channel_pairs(cp, side)) ...
                        + suffix + ".mat")), families);
                end
            end
            if any(~has_stats)
                warning("no first-level results for [%s] -- left out.", strjoin(families(~has_stats), ", "));
            end
            families = families(has_stats);
        end
        pairs = reshape(families(nchoosek(1:numel(families), 2)), [], 2);
    end
    if any(pairs(:, 1) == pairs(:, 2))
        error("a family cannot be contrasted with itself.");
    end
    needed = unique(pairs(:), 'stable')';
    missing = needed(~ismember(needed, families_x) | ~ismember(needed, families_y));
    if ~isempty(missing)
        error("[%s] not in the params.mat of both folders.", ...
            strjoin(missing, ", "));
    end

    template = load_template(folders(1), radius);
    if ~same_folder
        template_y = load_template(folders(2), radius);
        fields = ["X", "Y", "Z", "dx_r", "dy_r", "dz_r"];
        if ~all(arrayfun(@(f) isequal(template.(f), template_y.(f)), fields))
            error("%s and %s have different searchlight templates (grid or radius).", folders(1), folders(2));
        end
    end
    % per mask, leave out the centers whose sphere touches an excluded voxel
    masks = struct('name', "none", 'folder', "none", 'touched', []);
    if any(opts.masks ~= "none")
        if strlength(opts.common_mask_file) == 0
            opts.common_mask_file = string(commonmask_path);
        end
        grid_size = size(getfield(load(opts.common_mask_file, 'common_mask'), 'common_mask'));
        if ~isequal(double([template.X, template.Y, template.Z]), double(grid_size))
            error("the model's template grid [%s] is not the common mask's [%s].", ...
                num2str([template.X, template.Y, template.Z]), num2str(grid_size));
        end
        criteria = vx_exclusion_criteria(opts.masks(opts.masks ~= "none"), opts.qc_folder, grid_size, ...
            'group_q', opts.group_q, 'allow_participant', false);
        for ci = 1:numel(criteria)
            masks(end + 1) = struct('name', criteria(ci).spec, 'folder', criteria(ci).folder, ...
                'touched', sphere_touches_mask(criteria(ci).excluded, grid_size, template));
        end
    end
    masks = masks(ismember([masks.name], opts.masks));
    info_nifti = [];
    if opts.write_nifti
        if strlength(opts.info_nifti_file) > 0
            info_nifti = read_header(opts.info_nifti_file);
        else
            info_nifti = loadNiftiInfo(folders(1));
        end
    end

    % same sign flips for every test with the same number of subjects
    signs_of = containers.Map('KeyType', 'double', 'ValueType', 'any');
    levels = [opts.alpha, 0.01, 0.001];
    level_tags = ["fwe05", "fwe01", "fwe001"];
    rows = cell(0, 1);
    for cp = 1:size(channel_pairs, 1)
        ch = channel_pairs(cp, :);
        seeds = [seed_label(folders(1), ch(1)), seed_label(folders(2), ch(2))];
        maps = containers.Map();
        for side = 1:2
            for fam = needed
                key = map_key(folders(side), ch(side), fam);
                if ~isKey(maps, key)
                    maps(key) = load_map(folders(side), tag, suffix, fam, radius, ch(side), ismember("zstd", opts.variants));
                end
            end
        end
        for m = masks
            for variant = opts.variants
                for p = 1:size(pairs, 1)
                    fa = pairs(p, 1);
                    fb = pairs(p, 2);
                    M = [maps(map_key(folders(1), ch(1), fa)), maps(map_key(folders(1), ch(1), fb)), ...
                        maps(map_key(folders(2), ch(2), fa)), maps(map_key(folders(2), ch(2), fb))];
                    name = sprintf("%s_vs_%s__%s_vs_%s_rad%d", fa, fb, seeds(1), seeds(2), radius);
                    folder = fullfile(out_root, m.folder, variant, name);
                    if variant == "zstd" && any(arrayfun(@(s) isempty(s.loc), M))
                        warning("%s, zstd: no npcstd results for some of the four maps -- skipped.", name);
                        rows{end + 1, 1} = summary_row(m.name, variant, seeds, ch, fa, fb, NaN, NaN, nan(1, 3), nan(1, 6), ...
                            nan(1, 3), nan(1, 3), "skipped: no npcstd results", folder, folders);
                        continue
                    end

                    subjects = M(1).subjects;
                    centers = M(1).centers;
                    for k = 2:4
                        if ~isempty(setxor(M(k).subjects, subjects)) || numel(M(k).subjects) ~= numel(subjects)
                            error("%s: the four maps (%s and %s, seeds %s and %s) hold different subjects; the test is paired.", ...
                                name, fa, fb, seeds(1), seeds(2));
                        end
                        centers = intersect(centers, M(k).centers);
                    end
                    keep = true(numel(centers), 1);
                    if ~isempty(m.touched)
                        keep = ~m.touched(centers);
                    end
                    centers = centers(keep);
                    z = cell(1, 4);
                    for k = 1:4
                        [~, order] = ismember(subjects, M(k).subjects);
                        [~, cols] = ismember(centers, M(k).centers);
                        z{k} = M(k).z(order, cols);
                        if variant == "zstd"
                            loc = M(k).loc(order);
                            scale = M(k).scale(order);
                            z{k} = (z{k} - loc(:)) ./ scale(:);
                        end
                    end
                    dx = z{1} - z{2};
                    dy = z{3} - z{4};
                    d = dx - dy;
                    clear z

                    nb_subj = size(d, 1);
                    if ~isKey(signs_of, nb_subj)
                        rng(opts.rng_seed);
                        s = sign(randn(opts.nb_signflip, nb_subj));
                        s(s == 0) = 1;
                        signs_of(nb_subj) = s;
                    end
                    [t, p_fwe, maxabs] = signflip_twosided(d, signs_of(nb_subj));
                    thresholds = prctile(maxabs, 100 * (1 - levels));
                    x_gt_y = (t > 0) & (p_fwe <= levels(:));
                    y_gt_x = (t < 0) & (p_fwe <= levels(:));

                    % centers that are significant in the npc results of the two seeds
                    own = zeros(0, 1);
                    found_own = false;
                    for side = 1:2
                        for fam = [fa, fb]
                            [c_own, f_own] = own_passing(folders(side), tag, variant, m, fam, radius, ch(side));
                            own = [own; c_own(:)];
                            found_own = found_own || f_own;
                        end
                    end
                    own_counts = nan(1, 3);
                    if found_own
                        in_own = ismember(centers, own)';
                        own_counts = [nnz(in_own), nnz(x_gt_y(1, :) & in_own), nnz(y_gt_x(1, :) & in_own)];
                    end

                    if ~isfolder(folder)
                        mkdir(folder);
                    end
                    result = struct('family_a', fa, 'family_b', fb, 'seed_x', seeds(1), 'seed_y', seeds(2), ...
                        'folder_x', folders(1), 'folder_y', folders(2), 'channel_x', ch(1), 'channel_y', ch(2), ...
                        'radius', radius, 'variant', variant, 'mask', m.name, 'subjects', subjects, 'centers', centers, ...
                        't', t, 'p_fwe', p_fwe, 'mean_d', mean(d, 1), 'mean_dx', mean(dx, 1), 'mean_dy', mean(dy, 1), ...
                        'maxabs_null', maxabs, 'thresholds', thresholds, 'levels', levels, 'x_gt_y', x_gt_y, 'y_gt_x', y_gt_x, ...
                        'nb_signflip', opts.nb_signflip, 'rng_seed', opts.rng_seed);
                    save(fullfile(folder, "interaction_stats" + suffix + ".mat"), '-struct', 'result');
                    if opts.write_nifti
                        base = sprintf("Result_interaction_%s_vs_%s__%s_vs_%s_t_rad%d", fa, fb, seeds(1), seeds(2), radius);
                        write_center_map(folder, base, centers, t, template, info_nifti);
                        for li = 1:numel(levels)
                            pass = x_gt_y(li, :) | y_gt_x(li, :);
                            delete_map(folder, base + "_" + level_tags(li));
                            if any(pass)
                                write_center_map(folder, base + "_" + level_tags(li), centers(pass), t(pass), template, info_nifti);
                            end
                        end
                    end
                    counts = [nnz(x_gt_y(1, :)), nnz(y_gt_x(1, :)), nnz(x_gt_y(2, :)), nnz(y_gt_x(2, :)), ...
                        nnz(x_gt_y(3, :)), nnz(y_gt_x(3, :))];
                    rows{end + 1, 1} = summary_row(m.name, variant, seeds, ch, fa, fb, nb_subj, numel(centers), thresholds, ...
                        counts, [max(t), min(t), min(p_fwe)], own_counts, "ok", folder, folders);
                    fprintf("%s/%s %s -- %d centers, |t| > %.2f: " + ...
                        "%s - %s larger for %s at %d, for %s at %d\n", m.name, variant, name, ...
                        numel(centers), thresholds(1), fa, fb, seeds(1), counts(1), seeds(2), counts(2));
                end
            end
        end
    end

    T = vertcat(rows{:});
    if ~isfolder(out_root)
        mkdir(out_root);
    end
    summary_file = fullfile(out_root, sprintf("interaction_summary%s__%s_vs_%s_rad%d_n%d.csv", tag, ...
        seed_name(folders(1)), seed_name(folders(2)), radius, max(T.n_subjects)));
    writetable(T, summary_file);
    fprintf("summary written to %s\n", summary_file);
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

function key = map_key(folder, ch, fam)
    key = char(folder + "|" + ch + "|" + fam);
end

function M = load_map(folder, tag, suffix, fam, radius, ch, need_std)
% z of every subject and center, and the npcstd location and scale if needed
    stats_file = fullfile(folder, "wscv", "group", sprintf("temporal_null_firstlevel%s_stats_%s_rad%d_ch_%s", tag, fam, ...
        radius, ch) + suffix + ".mat");
    if ~isfile(stats_file)
        error("%s does not exist: run the first level (run_npc_analysis.m) for %s/%s first.", stats_file, fam, ch);
    end
    if ~ismember('z_parametric', who('-file', stats_file))
        error("%s has no z_parametric (an older first level).", stats_file);
    end
    R = load(stats_file, 'subjects', 'center_indices', 'z_parametric');
    M = struct('subjects', string(R.subjects(:))', 'centers', R.center_indices(:), 'z', R.z_parametric, ...
        'loc', [], 'scale', []);
    if ~need_std
        return
    end
    std_file = fullfile(folder, "wscv", "group_npcstd", sprintf("temporal_null_firstlevel%s_npcstd_%s_rad%d_ch_%s", tag, fam, ...
        radius, ch), "npc_stats" + suffix + ".mat");
    if isfile(std_file)
        S = load(std_file, 'subjects', 'std_loc_obs', 'std_scale_obs');
        [found, order] = ismember(M.subjects, string(S.subjects));
        if ~all(found) || numel(S.subjects) ~= numel(M.subjects)
            error("%s and %s hold different subjects -- " + ...
                "a run still in progress? Rerun run_npc_analysis first.", stats_file, std_file);
        end
        M.loc = S.std_loc_obs(order);
        M.scale = S.std_scale_obs(order);
    end
end

function template = load_template(folder, radius)
% template of the model, or rebuilt from the masks if there is no model.mat
    first_dir = fullfile(folder, "wscv", "temporal_null_firstlevel");
    found = dir(fullfile(first_dir, "sub-*", "model.mat"));
    if ~isempty(found)
        model = getfield(load(fullfile(found(1).folder, found(1).name), 'model'), 'model');
        template = model.targetRoiTemplate{find(model.targetRadius == radius, 1)};
        return
    end
    params = getfield(load(fullfile(folder, "params.mat"), 'params'), 'params');
    k = find(params.radius == radius, 1);
    if isempty(k)
        error("%s has no radius %g.", folder, radius);
    end
    masks = getfield(load(fullfile(folder, "masks.mat"), 'masks'), 'masks');
    target = masks.roi2_mask;
    if iscell(target)
        target = target{1};
    end
    template = create_template(size(target), radius, params.padding(k));
    fprintf("no model.mat in %s; template rebuilt " + ...
        "(grid [%s], radius %g, padding %g).\n", first_dir, num2str(size(target)), radius, params.padding(k));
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
% <seed>_<L|R>, channel "right" is the left seed
    hemi = "R";
    if ch == "right"
        hemi = "L";
    end
    label = seed_name(folder) + "_" + hemi;
end

function row = summary_row(mask, variant, seeds, ch, fa, fb, nb_subj, nb_centers, thresholds, counts, extremes, ...
        own_counts, status, folder, folders)
    row = table(string(mask), string(variant), seeds(1), seeds(2), string(fa), string(fb), nb_subj, nb_centers, ...
        thresholds(1), thresholds(2), thresholds(3), counts(1), counts(2), counts(3), counts(4), counts(5), counts(6), ...
        extremes(1), extremes(2), extremes(3), own_counts(1), own_counts(2), own_counts(3), string(status), ...
        ch(1), ch(2), folders(1), folders(2), string(folder), ...
        'VariableNames', ["mask", "variant", "seed_x", "seed_y", "family_a", "family_b", "n_subjects", "n_centers", ...
        "thr_fwe05", "thr_fwe01", "thr_fwe001", "n_x_gt_y_fwe05", "n_y_gt_x_fwe05", "n_x_gt_y_fwe01", "n_y_gt_x_fwe01", ...
        "n_x_gt_y_fwe001", "n_y_gt_x_fwe001", "max_t", "min_t", "min_p_fwe", ...
        "n_own_significant", "n_x_gt_y_fwe05_own", "n_y_gt_x_fwe05_own", "status", "channel_x", "channel_y", ...
        "folder_x", "folder_y", "folder"]);
end

function [centers, found] = own_passing(output_folder, tag, variant, m, fam, radius, ch)
% centers significant at fwe .05 in the npc or npcstd result, masked or not
    if variant == "zstd"
        test = "npcstd";
        roots = ["group_npcstd", "group_masked_npcstd"];
    else
        test = "npc";
        roots = ["group", "group_masked"];
    end
    name = sprintf("temporal_null_firstlevel%s_%s_%s_rad%d_ch_%s", tag, test, fam, radius, ch);
    if m.name == "none"
        file = fullfile(output_folder, "wscv", roots(1), name, "passing_centers.mat");
    else
        file = fullfile(output_folder, "wscv", roots(2), m.folder, name, "passing_centers.mat");
    end
    centers = zeros(0, 1);
    found = isfile(file);
    if found
        s = load(file, 'passing_centers');
        centers = s.passing_centers.fivecent{1};
    end
end

function write_center_map(folder, base, centers, values, template, info_nifti)
    outnifti = zeros([info_nifti.ImageSize(1:3), 1]);
    outnifti = drawnifti_from_template(outnifti, centers, template, double(values(:)), 1);
    outnifti(~isfinite(outnifti)) = 0;
    info_out = info_nifti;
    info_out.ImageSize = size(outnifti);
    info_out.PixelDimensions = info_out.PixelDimensions(1:numel(info_out.ImageSize));
    delete_map(folder, base);
    niftiwrite(single(outnifti), fullfile(folder, base), info_out, 'Compressed', true);
end

function delete_map(folder, base)
    for old = base + [".nii.gz", ".nii.nii.gz"]
        if isfile(fullfile(folder, old))
            delete(fullfile(folder, old));
        end
    end
end

function info = read_header(file)
    if endsWith(file, ".mat")
        info = getfield(load(file, 'info_nifti'), 'info_nifti');
    else
        info = niftiinfo(file);
    end
end
