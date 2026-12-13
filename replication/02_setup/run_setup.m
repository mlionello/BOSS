function status = run_setup()
% 02_setup: seed and target masks, common mask and regressors of the results folder (main with 'setup_only')
% REPL_STAGE=features copies the families of reference.features_dir instead of using those of 01_features,
% REPL_STAGE=setup copies params.mat, masks.mat and the common mask of the reference results folder
    cfg = repl_config();
    ws = repl_workspace(cfg);
    out_dir = fullfile(cfg.out_dir, '02_setup');
    chk = repl_checks("02_setup", out_dir);
    repl_need(ws, ["derivatives", "atlas", "spm12"], "02_setup");
    global feature_list commonmask_path;

    repl_stage_env(cfg, ws, "features");
    present = isfile(fullfile(ws.features_dir, "soundFeat_" + string(feature_list) + "_pca.mat"));
    if ~all(present)
        error("no family file for %s in %s -- run 01_features first, or REPL_STAGE=features.", ...
            strjoin(string(feature_list(~present)), ", "), ws.features_dir);
    end

    asked = repl_stage_env(cfg, ws, "setup");
    % a common mask copied from the reference by an earlier run is built again from the images
    repl_staged(ws, "drop", "COMMON_MASK.mat", cfg, asked);
    repl_staged(ws, "drop", "nifti_info.mat", cfg, asked);
    folder = repl_results_folder(cfg, ws, "workspace", false);
    if folder == ""
        folder = string(main(cfg.roi1_pattern, "allbrain", 'target_model', char(cfg.model_class), 'cpus', cfg.cpus, ...
            'radius', cfg.radius, 'padding', cfg.padding, 'suffix_folder', char(cfg.folder_suffix), 'setup_only', true));
    else
        fprintf("results folder %s exists, it is reused\n", folder);
    end
    [~, paths_nifti, sublist] = loadNiftiInfo(folder);
    if ~isfile(commonmask_path + ".mat")
        build_common_mask(paths_nifti, commonmask_path);
    end

    % participants and masks
    chk.equal("participants", numel(sublist), cfg.n_subjects);
    S = load(commonmask_path + ".mat", 'common_mask');
    common = S.common_mask ~= 0;
    if cfg.quick
        chk.info("common mask voxels", nnz(common), "built from the first participants only");
    else
        chk.equal("common mask voxels", nnz(common), 261691, "the analysis mask of the published results");
    end
    M = load(fullfile(folder, "masks.mat"), 'masks');
    seed = M.masks.roi1_mask{1 + (cfg.channel == "left")} ~= 0;
    target = M.masks.roi2_mask;
    if iscell(target)
        target = target{1};
    end
    target = target ~= 0;
    chk.holds(cfg.seed_label + ": seed has voxels in the common mask", nnz(seed & common) > 0);
    chk.info(cfg.seed_label + ": seed voxels, in the common mask", [nnz(seed), nnz(seed & common)]);
    chk.info("target mask voxels, in the common mask", [nnz(target), nnz(target & common)]);

    % regressors
    P = load(fullfile(folder, "params.mat"), 'params');
    params = P.params;
    chk.equal("radius, padding", [params.radius(:)', params.padding(:)'], [cfg.radius, cfg.padding]);
    chk.equal("target model", string(params.target_model), cfg.model_class);
    chk.equal("families of params.mat", sort(string(params.feature_names)), sort(string(feature_list)));
    fresh = get_music_features(struct(), feature_list, 20);
    same = isequal(string(fresh.feature_names), string(params.feature_names)) && ...
        isequal(size(fresh.feature_regressors), size(params.feature_regressors));
    for i = 1:numel(fresh.feature_regressors)
        same = same && max(abs(fresh.feature_regressors{i} - params.feature_regressors{i}), [], 'all') < 1e-10;
    end
    chk.holds("params.mat holds the regressors of the families built in 01_features", same, ...
        "if not, delete the results folder and run this step again");
    for i = 1:numel(params.feature_regressors)
        regressors = params.feature_regressors{i};
        chk.holds(string(params.feature_names{i}) + ": same regressors in both channels", ...
            isequal(size(regressors, 3), 2) && isequal(regressors(:, :, 1), regressors(:, :, 2)));
    end

    % against the reference results folder
    ref_folder = repl_results_folder(cfg, ws, "reference", false);
    if ref_folder == "" || cfg.quick
        chk.skip("masks and regressors vs reference", "needs reference.results_root and the full mode");
    else
        compare_with_reference(chk, cfg, ref_folder, params, seed, target, common);
    end
    status = chk.finish();
end

function compare_with_reference(chk, cfg, ref_folder, params, seed, target, common)
    R = load(fullfile(ref_folder, "masks.mat"), 'masks');
    ref_seed = R.masks.roi1_mask{1 + (cfg.channel == "left")} ~= 0;
    ref_target = R.masks.roi2_mask;
    if iscell(ref_target)
        ref_target = ref_target{1};
    end
    chk.equal("seed mask identical to the reference", isequal(seed, ref_seed), true);
    chk.equal("target mask identical to the reference", isequal(target ~= 0, ref_target ~= 0), true);
    ref_common_file = fullfile(fileparts(cfg.reference.results_root), "COMMON_MASK.mat");
    if isfile(ref_common_file)
        C = load(ref_common_file, 'common_mask');
        chk.equal("common mask identical to the reference", isequal(common, C.common_mask ~= 0), true, ...
            sprintf("%d voxels here, %d in the reference", nnz(common), nnz(C.common_mask)));
    end
    Rp = load(fullfile(ref_folder, "params.mat"), 'params');
    for fam = cfg.families
        i = find(string(params.feature_names) == fam, 1);
        j = find(string(Rp.params.feature_names) == fam, 1);
        a = params.feature_regressors{i}(:, :, 1);
        b = Rp.params.feature_regressors{j}(:, :, 1);
        chk.equal(fam + ": components", size(a, 2), size(b, 2));
        if size(a, 2) == size(b, 2)
            r = arrayfun(@(c) abs(corr(a(:, c), b(:, c))), 1:size(a, 2));
            chk.within(fam + ": |r| of the regressors with the reference", min(r), cfg.tol.component_corr_min, 1);
        end
    end
end
