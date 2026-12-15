function status = run_voxel_exclusion()
% 04_voxel_exclusion: voxel quality control of the participants' images and the npc and npcstd tests without the
% centres whose sphere holds an excluded voxel (FDR 0.05 within each participant, voxels flagged by k or more of them)
% REPL_STAGE=qc copies the quality control of reference.voxel_qc_dir, so no image is read
% REPL_SOURCE=reference (or REPL_RESULTS=<folder>) runs the masked tests on a reference results folder, whose
% results are then written to replication/out
    cfg = repl_config();
    ws = repl_workspace(cfg);
    out_dir = fullfile(cfg.out_dir, '04_voxel_exclusion');
    chk = repl_checks("04_voxel_exclusion", out_dir);
    global commonmask_path;

    staged = repl_stage_env(cfg, ws, "qc");
    % a quality control copied from the reference by an earlier run is computed again from the images
    repl_staged(ws, "drop", "voxel_qc", cfg, staged);
    folder = repl_results_folder(cfg, ws);
    fprintf("results folder %s\n", folder);
    repl_common_mask(ws, folder);

    tag = extractBefore(cfg.mask_rule, "@");
    token = regexp(tag, '^(fdr|range|sd|robust_z)(.+)$', 'tokens', 'once');
    flags_file = fullfile(ws.qc_dir, tag, "outlier_flags.mat");
    if ~isfile(flags_file)
        repl_need(ws, "derivatives", "04_voxel_exclusion");
        mask_remove_vxoutliers('criterion', string(token{1}), 'threshold', str2double(token{2}), 'qc_folder', ws.qc_dir);
    end

    S = load(commonmask_path + ".mat", 'common_mask');
    common = S.common_mask ~= 0;
    c = vx_exclusion_criteria(cfg.mask_rule, ws.qc_dir, size(common), 'allow_participant', false);
    F = load(flags_file, 'flags', 'mask_indices');  % voxels of the common mask x participants
    flag_rate = 100 * mean(double(F.flags), 1);
    chk.info("share of each participant's voxels flagged (%)", flag_rate);
    chk.info("group count k, excluded voxels, share of the common mask (%)", [c.k, numel(c.excluded), 100 * numel(c.excluded) / nnz(common)]);
    if ~cfg.quick
        chk.equal("group count k", c.k, 5, "published: k = 5 of 25");
        chk.within("share of each participant's voxels flagged (0.8-4.8%)", flag_rate, 0.75, 4.85);
        chk.equal("excluded voxels", numel(c.excluded), 13836, "published: 13,836 voxels");
        chk.close("excluded share of the common mask (%)", 100 * numel(c.excluded) / nnz(common), 5.3, 'abs', 0.05);
        if strlength(cfg.reference.voxel_qc_dir) > 0 && ~staged
            R = load(fullfile(cfg.reference.voxel_qc_dir, tag, "outlier_flags.mat"), 'flags', 'mask_indices');
            chk.equal("voxel flags identical to the reference", ...
                isequal(logical(R.flags), logical(F.flags)) && isequal(R.mask_indices, F.mask_indices), true);
        end
    end

    published = readtable(fullfile(cfg.reference_dir, 'map_summary.csv'), 'TextType', 'string');
    published = published(published.mask == "fdr0.05_k5", :);
    ref_folder = repl_results_folder(cfg, ws, "reference", false);
    for variant = ["npc", "npcstd"]
        group_masked = "group_masked";
        if variant == "npcstd"
            group_masked = "group_masked_npcstd";
        end
        out_root = repl_masked_root(cfg, ws, folder, variant);
        T = masked_group_tests(folder, 'criteria', cfg.mask_rule, 'qc_folder', ws.qc_dir, 'radius', cfg.radius, ...
            'channels', cfg.channel, 'families', cfg.families, 'npc_variant', variant, 'out_root', out_root, ...
            'info_nifti_file', fullfile(ws.data_dir, 'nifti_info.mat'), 'common_mask_file', commonmask_path + ".mat");
        if isempty(T)
            error("no %s results in %s -- run 03_group_tests first.", variant, folder);
        end
        for fam = cfg.families
            row = T(T.family == fam & T.channel == cfg.channel, :);
            tag_text = variant + " " + fam + ": ";
            chk.info(tag_text + "centres kept, removed (%)", [row.n_centers_kept, row.pct_centers_removed]);
            chk.info(tag_text + "centres significant before / after the exclusion, lost, gained", ...
                [row.n_fwe05_unmasked, row.n_fwe05_masked, row.n_fwe05_lost, row.n_fwe05_gained]);
            chk.info(tag_text + "FWE .05 threshold before / after", [row.thr05_unmasked, row.thr05_masked]);
            if cfg.quick
                continue
            end
            pub = published(published.variant == variant & published.family == fam, :);
            chk.close(tag_text + "centres removed (%)", row.pct_centers_removed, 2.0, 'abs', 0.05, 'note', "published: 2.0%");
            chk.close(tag_text + "centres significant after the exclusion vs published", row.n_fwe05_masked, pub.n_centres, ...
                'rel', cfg.tol.count_rel);
            chk.close(tag_text + "FWE .05 threshold after the exclusion vs published", row.thr05_masked, pub.fwe05_threshold, ...
                'rel', cfg.tol.threshold_rel);
            if ref_folder ~= "" && isfile(fullfile(ref_folder, "wscv", group_masked, "mask_comparison_rad1.csv"))
                Rc = readtable(fullfile(ref_folder, "wscv", group_masked, "mask_comparison_rad1.csv"), 'TextType', 'string');
                Rc = Rc(Rc.mask == c.folder & Rc.channel == cfg.channel & Rc.family == fam, :);
                if ~isempty(Rc)
                    chk.equal(tag_text + "centres kept vs reference", row.n_centers_kept, Rc.n_centers_kept);
                    chk.close(tag_text + "centres significant after the exclusion vs reference", row.n_fwe05_masked, ...
                        Rc.n_fwe05_masked, 'rel', cfg.tol.count_rel, 'abs', 1);
                end
            end
            if ref_folder ~= ""
                test_dir = sprintf("temporal_null_firstlevel_%s_%s_rad%d_ch_%s", variant, fam, cfg.radius, cfg.channel);
                repl_compare_maps(chk, cfg, fullfile(out_root, c.folder, test_dir), ...
                    fullfile(ref_folder, "wscv", group_masked, c.folder, test_dir), variant + " " + fam + " " + c.folder);
            end
        end
    end
    status = chk.finish();
end
