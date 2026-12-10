function status = run_tables()
% 05_tables: map summary and cluster tables of the npc and npcstd maps of the seed, without and with the voxel exclusion
% (the tables of the manuscript's results and supplement), against the published ones
% needs, in inputs.atlas, HCPex_resampled.nii.gz and labels_HCPex.txt, and SPM12's Neuromorphometrics labels
    cfg = repl_config();
    ws = repl_workspace(cfg);
    out_dir = fullfile(cfg.out_dir, '05_tables');
    chk = repl_checks("05_tables", out_dir);
    repl_need(ws, ["atlas", "spm12"], "05_tables");

    atlas_dir = fullfile(ws.data_dir, 'atlas');
    for file = ["HCPex_resampled.nii.gz", "labels_HCPex.txt"]
        if ~isfile(fullfile(atlas_dir, file))
            error("%s is not in inputs.atlas (%s), see replication/README.md.", file, cfg.inputs.atlas);
        end
    end
    nmm_file = fullfile(fileparts(which('spm_hrf')), 'tpm', 'labels_Neuromorphometrics.nii');
    if ~isfile(nmm_file)
        error("%s not found: SPM12's tpm folder is needed.", nmm_file);
    end
    atlas = repl_atlas(atlas_dir, nmm_file);

    folder = repl_results_folder(cfg, ws);
    fprintf("results folder %s\n", folder);
    published_summary = readtable(fullfile(cfg.reference_dir, 'map_summary.csv'), 'TextType', 'string');
    published_clusters = readtable(fullfile(cfg.reference_dir, 'clusters.csv'), 'TextType', 'string');

    for variant = ["npc", "npcstd"]
        group = "group";
        if variant == "npcstd"
            group = "group_npcstd";
        end
        targets = struct('mask', "none", 'root', fullfile(folder, "wscv", group));
        masked = repl_masked_folder(cfg, ws, folder, variant);
        if masked ~= ""
            mask_name = regexp(masked, '[^/\\]+$', 'match', 'once');  % fileparts would cut at the dot of fdr0.05
            targets(2) = struct('mask', string(mask_name), 'root', masked);
        else
            chk.skip(variant + ": tables after the voxel exclusion", "no mask folder from 04_voxel_exclusion");
        end
        for t = targets
            [summary, clusters, fisher_error] = repl_map_tables(cfg, folder, variant, t.root, atlas);
            name = variant + "_" + t.mask;
            if ~isfolder(fullfile(out_dir, name))
                mkdir(fullfile(out_dir, name));
            end
            writetable(summary, fullfile(out_dir, name, "map_summary.csv"));
            writetable(clusters, fullfile(out_dir, name, "clusters.csv"));
            chk.close(name + ": Fisher terms of the participants sum to the statistic of the test (largest relative error)", ...
                fisher_error, 0, 'abs', 1e-8);
            if cfg.quick
                continue
            end
            check_summary(chk, name, summary, published_summary(published_summary.variant == variant & published_summary.mask == t.mask, :));
            check_clusters(chk, name, clusters, published_clusters(published_clusters.variant == variant & published_clusters.mask == t.mask, :), cfg);
        end
    end
    if cfg.quick
        chk.skip("tables vs published", "quick mode: the participants are not those of the published tables");
    end
    status = chk.finish();
end

function check_summary(chk, name, mine, pub)
    columns = ["n_centres", "pct_auditory", "drop_median_pct", "drop_max_pct", "participants_positive_median_pct", ...
        "largest_share_median_pct", "kept_pct", "fwe05_threshold", "peak_over_threshold"];
    abs_tol = [1, 0.5, 0.005, 0.005, 0.01, 0.01, 0.01, 0.001, 0.001];
    rel_tol = [0.005, 0, 0, 0, 0, 0, 0, 0.001, 0.001];
    for fam = unique(pub.family, 'stable')'
        a = mine(mine.family == fam, :);
        b = pub(pub.family == fam, :);
        if isempty(a)
            chk.holds(name + " " + fam + ": in the summary", false);
            continue
        end
        for c = 1:numel(columns)
            chk.close(name + " " + fam + ": " + columns(c), a.(columns(c)), b.(columns(c)), 'abs', abs_tol(c), 'rel', rel_tol(c));
        end
    end
end

function check_clusters(chk, name, mine, pub, cfg)
    for fam = unique(pub.family, 'stable')'
        a = mine(mine.family == fam, :);
        b = pub(pub.family == fam, :);
        tag = name + " " + fam + ": ";
        chk.equal(tag + "clusters of at least 10 centres", height(a), height(b));
        n = min(height(a), height(b));
        if n == 0
            continue
        end
        a = a(1:n, :);
        b = b(1:n, :);
        chk.close(tag + "extent of the clusters", a.extent, b.extent, 'rel', cfg.tol.count_rel, 'abs', 1);
        chk.close(tag + "peak statistic over the threshold", a.peak_over_threshold, b.peak_over_threshold, 'rel', cfg.tol.threshold_rel);
        chk.equal(tag + "parcel of the peak", string(a.peak_parcel), string(b.peak_parcel));
        chk.close(tag + "peak and 90th percentile of the drop (%)", [a.drop_peak_pct; a.drop_p90_pct], [b.drop_peak_pct; b.drop_p90_pct], 'abs', 0.005);
        chk.close(tag + "barycentre (mm)", [a.bary_x; a.bary_y; a.bary_z], [b.bary_x; b.bary_y; b.bary_z], 'abs', 0.15);
        chk.equal(tag + "parcel of the barycentre", string(a.bary_parcel), string(b.bary_parcel));
    end
end
