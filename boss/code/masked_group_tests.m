function comparison = masked_group_tests(output_folder, opts)
% npc group test without the centers whose sphere touches an excluded voxel
% one folder per mask in opts.out_root, verdicts in mask_comparison_rad<r>.csv
arguments
    output_folder (1,1) string
    opts.criteria (1,:) string = strings(1, 0)
    opts.qc_folder (1,1) string = ""
    opts.group_q (1,1) double {mustBePositive} = 0.05
    opts.tests (1,:) string {mustBeMember(opts.tests, "npc")} = "npc"
    opts.radius (1,1) double = 1
    opts.channels (1,:) string {mustBeMember(opts.channels, ["left", "right"])} = ["left", "right"]
    opts.families (1,:) string = strings(1, 0)
    opts.null_type (1,1) string {mustBeMember(opts.null_type, "circshift")} = "circshift"
    opts.suffix_results = []
    opts.block_size (1,1) double {mustBeInteger, mustBePositive} = 2000
    opts.out_root (1,1) string = ""
    opts.info_nifti_file (1,1) string = ""
    opts.common_mask_file (1,1) string = ""
    opts.npc_variant (1,1) string {mustBeMember(opts.npc_variant, ["npc", "npcstd"])} = "npc"
    opts.skip_if_current (1,1) logical = false
end

    addpath('../');
    constants();
    global res_path data_path commonmask_path pkg_folder;
    addpath(fullfile(pkg_folder, 'code'), fullfile(pkg_folder, 'code', 'utils'), fullfile(pkg_folder, 'code', 'core'), ...
        fullfile(pkg_folder, 'code', 'searchlight'));
    if ~isfolder(output_folder)
        output_folder = string(fullfile(res_path, output_folder));
    end
    if ~isfile(fullfile(output_folder, "params.mat"))
        error("%s is not a results folder (no params.mat).", output_folder);
    end
    if strlength(opts.qc_folder) == 0
        opts.qc_folder = string(fullfile(data_path, 'voxel_qc'));
    end
    out_root = opts.out_root;
    if strlength(out_root) == 0 && opts.npc_variant == "npcstd"
        out_root = fullfile(output_folder, "wscv", "group_masked_npcstd");
    elseif strlength(out_root) == 0
        out_root = fullfile(output_folder, "wscv", "group_masked");
    end
    if ~isfolder(out_root)
        mkdir(out_root);
    end
    tag = null_tag(opts.null_type);
    suffix = getSuffix(opts.suffix_results);
    params = getfield(load(fullfile(output_folder, "params.mat"), 'params'), 'params');
    families = opts.families;
    if isempty(families)
        families = reshape(string(params.feature_names), 1, []);
    end
    radius = opts.radius;
    rad_i = find(params.radius == radius, 1);
    if isempty(rad_i)
        error("radius %g is not among this run's [%s].", radius, num2str(params.radius));
    end
    group_dir = fullfile(output_folder, "wscv", "group");
    first_dir = fullfile(output_folder, "wscv", "temporal_null_firstlevel");

    M = load(fullfile(output_folder, "masks.mat"), 'masks');
    if strlength(opts.common_mask_file) == 0
        opts.common_mask_file = string(commonmask_path);
    end
    common = getfield(load(opts.common_mask_file, 'common_mask'), 'common_mask') ~= 0;
    grid_size = size(common);
    % seed voxels in the common mask: only counted, the seeds are not masked
    seed_idx = struct('right', find((M.masks.roi1_mask{1} ~= 0) & common), ...
        'left', find((M.masks.roi1_mask{2} ~= 0) & common));
    criteria = vx_exclusion_criteria(opts.criteria, opts.qc_folder, grid_size, 'group_q', opts.group_q, ...
        'allow_participant', false);
    if strlength(opts.info_nifti_file) > 0
        info_nifti = read_header(opts.info_nifti_file);
    else
        info_nifti = loadNiftiInfo(output_folder);
    end

    has = struct('npc', false);
    for ch = opts.channels
        for fam = families
            has.npc = has.npc || isfile(npc_acc_file(first_dir, tag, fam, radius, ch, opts.npc_variant));
        end
    end
    run = struct('npc', has.npc && ismember("npc", opts.tests));
    if opts.npc_variant == "npcstd"
        fprintf("%s -- npcstd test %s\n", output_folder, yesno(run.npc, has.npc));
    else
        fprintf("%s -- tests: npc %s\n", output_folder, yesno(run.npc, has.npc));
    end
    % one criterion per output folder
    [~, first] = unique([criteria.folder], 'stable');
    criteria = criteria(sort(first));

    % keep the results that are newer than everything they read
    if opts.skip_if_current && run.npc
        inputs = strings(1, 0);
        keys = strings(0, 1);
        for ch = opts.channels
            for fam = families
                inputs = [inputs, npc_acc_file(first_dir, tag, fam, radius, ch, opts.npc_variant), ...
                    fullfile(npc_group_root(output_folder, tag, opts.npc_variant, fam, radius, ch), "npc_stats" + suffix + ".mat"), ...
                    fullfile(group_dir, sprintf("temporal_null_firstlevel%s_stats_%s_rad%d_ch_%s", tag, fam, radius, ch) + ...
                    suffix + ".mat")];
                keys = [keys; [criteria.folder]' + "|" + ch + "|" + fam];
            end
        end
        label = npc_test_label(opts.npc_variant);
        [current, comparison, why] = results_current(fullfile(out_root, sprintf("mask_comparison%s_rad%d.csv", tag, radius)), ...
            inputs, ["mask", "channel", "family"], keys, 'row_filter', @(T) T.test == label);
        if current
            fprintf("%s -- %s results of %d masks x %d channels x %d families are current: " + ...
                "kept ('skip_if_current', false recomputes them).\n", out_root, opts.npc_variant, numel(criteria), ...
                numel(opts.channels), numel(families));
            return
        end
        fprintf("%s -- recomputing (%s).\n", out_root, why);
    end

    nb_crit = numel(criteria);
    seed_excluded = zeros(nb_crit, 2);
    for ci = 1:nb_crit
        c = criteria(ci);
        seed_excluded(ci, :) = [nnz(ismember(seed_idx.left, c.excluded)), nnz(ismember(seed_idx.right, c.excluded))];
        prepare_mask_folder(fullfile(out_root, c.folder), c, grid_size, info_nifti, seed_excluded(ci, :));
        fprintf("  mask %-16s %-40s %7d voxels excluded (%.1f%% of the common mask); seed voxels excluded: left-channel seed %d, right-channel seed %d\n", ...
            c.folder, c.label, numel(c.excluded), 100 * numel(c.excluded) / nnz(common), seed_excluded(ci, 1), ...
            seed_excluded(ci, 2));
        if any(seed_excluded(ci, :))
            warning("%s excludes seed voxels (%d / %d): applied to the target only, the seed is unchanged", c.folder, seed_excluded(ci, 1), seed_excluded(ci, 2));
        end
    end

    rows = {};
    if run.npc
        rows{end + 1} = npc_tests(output_folder, first_dir, group_dir, out_root, criteria, families, radius, ...
            opts, tag, suffix, info_nifti, grid_size);
    end
    comparison = vertcat(rows{:});
    if isempty(comparison)
        fprintf("nothing to do.\n");
        return
    end
    [~, mi] = ismember(comparison.mask, [criteria.folder]);
    comparison.seed_voxels_excluded = reshape(seed_excluded(sub2ind(size(seed_excluded), mi, ...
        1 + (comparison.channel == "right"))), [], 1);
    out_file = fullfile(out_root, sprintf("mask_comparison%s_rad%d.csv", tag, radius));
    writetable(comparison, out_file);
    fprintf("comparison -> %s\n", out_file);
end

function T = npc_tests(output_folder, first_dir, group_dir, out_root, criteria, families, radius, opts, tag, suffix, ...
        info_nifti, grid_size)
% null maxima over the kept centers, read from the accumulator in blocks
    nb_crit = numel(criteria);
    rows = cell(0, 1);
    summaries = repmat({cell(0, 1)}, nb_crit, 1);
    model = [];
    touched = cell(nb_crit, 1);
    variant = opts.npc_variant;
    test_label = npc_test_label(variant);
    for ch = opts.channels
        for fam = families
            acc_file = npc_acc_file(first_dir, tag, fam, radius, ch, variant);
            unmasked_root = npc_group_root(output_folder, tag, variant, fam, radius, ch);
            stats_file = fullfile(unmasked_root, "npc_stats" + suffix + ".mat");
            subj_file = fullfile(group_dir, sprintf("temporal_null_firstlevel%s_stats_%s_rad%d_ch_%s", tag, fam, radius, ch) + ...
                suffix + ".mat");
            if ~(isfile(acc_file) && isfile(stats_file) && isfile(subj_file))
                fprintf("npc %s/%s -- accumulator or group result missing, skipped\n", fam, ch);
                continue
            end
            S = load(stats_file);
            R = load(subj_file, 'subjects', 'center_indices', 'z_parametric', 'corr_full', 'corr_res_real');
            centers = S.center_indices(:);
            if ~isequal(R.center_indices(:), centers) || size(R.z_parametric, 2) ~= numel(centers)
                error("%s and %s hold different centres.", stats_file, subj_file);
            end
            z_all = double(R.z_parametric);
            extra = struct();
            if variant == "npcstd"
                [found, order] = ismember(string(R.subjects), string(S.subjects));
                if ~all(found) || numel(R.subjects) ~= numel(S.subjects)
                    error("%s and %s hold different participants -- a run still " + ...
                        "in progress? Rerun run_npc_analysis first.", subj_file, stats_file);
                end
                z_all = (z_all - S.std_loc_obs(order)') ./ S.std_scale_obs(order)';
                extra = struct('subjects', S.subjects, 'std_loc_obs', S.std_loc_obs, 'std_scale_obs', S.std_scale_obs, ...
                    'std_n_centers', S.std_n_centers);
            end
            if isempty(model)
                model = getfield(load(fullfile(first_dir, "sub-" + R.subjects(1), "model.mat"), 'model'), 'model');
                template = model.targetRoiTemplate{find(model.targetRadius == radius, 1)};
                check_template(template, grid_size);
                for ci = 1:nb_crit
                    touched{ci} = sphere_touches_mask(criteria(ci).excluded, grid_size, template);
                end
            end
            kept = false(nb_crit, numel(centers));
            for ci = 1:nb_crit
                kept(ci, :) = ~touched{ci}(centers);
            end

            m = matfile(acc_file);
            acc_subjects = m.subjects;
            acc_draws = m.draws;
            acc_rule = m.u_rule;
            if ~isempty(setxor(string(acc_subjects), string(R.subjects))) || ~isequal(double(acc_draws(:)), double(S.draws(:))) ...
                    || string(acc_rule) ~= string(S.u_rule)
                error(["%s holds other subjects, draws or u-rule than the stored result " ...
                    "%s -- a run still in progress? Rerun run_npc_analysis first."], acc_file, stats_file);
            end
            ref = m.ref_centers;
            [in_ref, ref_col] = ismember(centers, ref(:));
            if ~all(in_ref)
                error("%d stored centres are missing from %s.", nnz(~in_ref), acc_file);
            end
            nb_draws = size(m, 'acc', 1);
            nb_ref = numel(ref);
            % max over centers of each null draw, over all and over those kept by each mask
            max_all = -Inf(nb_draws, 1, 'single');
            max_mask = -Inf(nb_draws, nb_crit, 'single');
            t0 = tic;
            for lo = 1:opts.block_size:nb_ref
                hi = min(lo + opts.block_size - 1, nb_ref);
                sel = ref_col >= lo & ref_col <= hi;
                if ~any(sel)
                    continue
                end
                block = m.acc(:, lo:hi);
                cols = ref_col(sel) - lo + 1;
                max_all = max(max_all, max(block(:, cols), [], 2));
                kept_sel = kept(:, sel);
                for ci = 1:nb_crit
                    cc = cols(kept_sel(ci, :));
                    if ~isempty(cc)
                        max_mask(:, ci) = max(max_mask(:, ci), max(block(:, cc), [], 2));
                    end
                end
            end
            % the stored maximum has to be reproduced
            if ~isequal(double(max_all), S.maxstat(:))
                error("%s does not reproduce the stored maximum of %s -- a run still " + ...
                    "in progress? Rerun run_npc_analysis first.", acc_file, stats_file);
            end
            fprintf("npc %s/%s -- %d draws x %d centres read in %.0f s, stored maximum reproduced\n", ...
                fam, ch, nb_draws, numel(centers), toc(t0));

            for ci = 1:nb_crit
                k = kept(ci, :);
                c = criteria(ci);
                if ~any(k)
                    fprintf("npc %s/%s -- %s keeps no centre, skipped\n", fam, ch, c.folder);
                    continue
                end
                maxstat = double(max_mask(:, ci));
                root = fullfile(out_root, c.folder, sprintf("temporal_null_firstlevel%s_%s_%s_rad%d_ch_%s", tag, variant, fam, ...
                    radius, ch));
                z = z_all(:, k);
                write_npc_group(S.X_obs(k), [], double(S.draws(:))', output_folder, fam, radius, ch, ...
                    suffix, centers(k), model, info_nifti, z, 0.5 * erfc(z / sqrt(2)), double(R.corr_full(:, k)), ...
                    double(R.corr_res_real(:, k)), reshape(string(R.subjects), 1, []), 'tag', tag, 'u_rule', S.u_rule, ...
                    'group_root', root, 'maxstat', maxstat, 'variant', variant, 'extra', extra);
                res = npc_fwe_from_maxstat(S.X_obs(k), maxstat);
                rows{end + 1, 1} = comparison_row(c.folder, c.label, test_label, ch, fam, numel(centers), nnz(k), ...
                    prctile(S.maxstat, 95), prctile(maxstat, 95), [S.fivecent; S.cent; S.mill], ...
                    expand([res.fivecent; res.cent; res.mill], k), k, min(res.pval_fwe));
                summaries{ci}{end + 1, 1} = table(ch, fam, numel(R.subjects), nnz(k), numel(maxstat), prctile(maxstat, 95), ...
                    nnz(res.fivecent), nnz(res.cent), nnz(res.mill), max(res.X_obs), min(res.pval_fwe), string(root), ...
                    'VariableNames', ["channel", "family", "n_subjects", "n_centers", "n_null_draws", "maxstat_p95", ...
                    "n_fwe05", "n_fwe01", "n_fwe001", "max_X2", "min_p_fwe", "folder"]);
            end
        end
    end
    for ci = 1:nb_crit
        if ~isempty(summaries{ci})
            Tsum = vertcat(summaries{ci}{:});
            writetable(Tsum, fullfile(out_root, criteria(ci).folder, sprintf("%s_summary%s_rad%d_n%d.csv", variant, tag, ...
                radius, Tsum.n_subjects(1))));
        end
    end
    T = vertcat(rows{:});
end

function row = comparison_row(mask, label, test, ch, fam, nb_all, nb_kept, thr_all, thr_mask, levels_all, levels_mask, kept, min_p)
    levels_all = logical(levels_all);
    levels_mask = logical(levels_mask);
    kept = reshape(logical(kept), 1, []);
    assert(isequal(size(levels_all), size(levels_mask), [3, numel(kept)]), "verdicts must be [3 x n_centers]");
    n = @(x) nnz(x);
    row = table(string(mask), string(label), string(test), string(ch), string(fam), nb_all, nb_kept, ...
        100 * (1 - nb_kept / nb_all), thr_all, thr_mask, n(levels_all(1, :)), n(levels_mask(1, :)), ...
        n(levels_all(1, :) & ~kept), n(levels_mask(1, :) & ~levels_all(1, :)), n(levels_all(2, :)), n(levels_mask(2, :)), ...
        n(levels_all(3, :)), n(levels_mask(3, :)), min_p, 'VariableNames', ["mask", "label", "test", "channel", "family", ...
        "n_centers", "n_centers_kept", "pct_centers_removed", "thr05_unmasked", "thr05_masked", "n_fwe05_unmasked", ...
        "n_fwe05_masked", "n_fwe05_lost", "n_fwe05_gained", "n_fwe01_unmasked", "n_fwe01_masked", "n_fwe001_unmasked", ...
        "n_fwe001_masked", "min_p_fwe_masked"]);
end

function full = expand(levels, kept)
% verdicts of the kept centers back on all the centers
    kept = reshape(logical(kept), 1, []);
    full = false(size(levels, 1), numel(kept));
    full(:, kept) = levels;
end

function prepare_mask_folder(folder, c, grid_size, info_nifti, seed_excluded)
    info_file = fullfile(folder, "mask_info.mat");
    excluded = sort(c.excluded(:));
    if isfile(info_file)
        old = load(info_file, 'excluded');
        if ~isequal(sort(old.excluded(:)), excluded)
            error("%s was made for another mask (%d voxels, now %d) -- " + ...
                "delete or rename it to recompute.", folder, numel(old.excluded), numel(excluded));
        end
    end
    if ~isfolder(folder)
        mkdir(folder);
    end
    spec = c.spec; label = c.label; k = c.k; k_rule = c.k_rule; group_q = c.group_q;
    seed_voxels_excluded = struct('left_channel_seed', seed_excluded(1), 'right_channel_seed', seed_excluded(2));
    save(info_file, 'spec', 'label', 'k', 'k_rule', 'group_q', 'excluded', 'grid_size', 'seed_voxels_excluded');
    write_vx_map(single(ones(numel(excluded), 1)), excluded, grid_size, info_nifti, fullfile(folder, "excluded_voxels"));
end

function check_template(template, grid_size)
    if ~isequal(double(template.volShape(1:3)), grid_size)
        error("the model's template is for a %s grid, the masks %s.", ...
            mat2str(template.volShape), mat2str(grid_size));
    end
end

function label = npc_test_label(variant)
    label = "npc (Rule B)";
    if variant == "npcstd"
        label = "npcstd (Rule B, standardized maps)";
    end
end

function f = npc_acc_file(first_dir, tag, fam, radius, ch, variant)
    f = fullfile(first_dir, sprintf("%s%s_%s_rad%d_ch_%s.mat", variant, tag, fam, radius, ch));
end

function d = npc_group_root(output_folder, tag, variant, fam, radius, ch)
    group = "group";
    if variant == "npcstd"
        group = "group_npcstd";
    end
    d = fullfile(output_folder, "wscv", group, sprintf("temporal_null_firstlevel%s_%s_%s_rad%d_ch_%s", tag, variant, fam, ...
        radius, ch));
end

function info = read_header(file)
    if endsWith(file, ".mat")
        info = getfield(load(file, 'info_nifti'), 'info_nifti');
    else
        info = niftiinfo(file);
    end
end

function s = yesno(will_run, available)
    if will_run
        s = "yes";
    elseif available
        s = "available, not requested";
    else
        s = "not in this folder";
    end
end
