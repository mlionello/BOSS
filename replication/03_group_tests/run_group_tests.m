function status = run_group_tests()
% 03_group_tests: first level of the circular-shift null for each participant, then the npc and npcstd
% group tests (run_npc_analysis), against the published counts and thresholds
% REPL_STAGE=setup copies params.mat, masks.mat and the common mask of the reference results folder
    cfg = repl_config();
    ws = repl_workspace(cfg);
    out_dir = fullfile(cfg.out_dir, '03_group_tests');
    chk = repl_checks("03_group_tests", out_dir);
    repl_need(ws, ["derivatives", "spm12"], "03_group_tests");

    repl_stage_env(cfg, ws, "setup");
    repl_results_folder(cfg, ws, "workspace");  % made by 02_setup, stops here if it is missing

    folder = run_npc_analysis(cfg.roi1_pattern, cfg.seed_name, "", 'radius', cfg.radius, 'padding', cfg.padding, ...
        'cpus', cfg.cpus, 'target_model', cfg.target_model, 'n_subjects', cfg.n_subjects, 'channels', cfg.channel, ...
        'families', cfg.families, 'n_npc_draws', cfg.n_npc_draws, 'run_npcstd', true, 'run_masked_group_tests', false);
    folder = string(folder);

    published = readtable(fullfile(cfg.reference_dir, 'map_summary.csv'), 'TextType', 'string');
    published = published(published.mask == "none", :);
    ref_folder = repl_results_folder(cfg, ws, "reference", false);
    shifts = readtable(fullfile(cfg.reference_dir, 'families.csv'), 'TextType', 'string');

    for variant = ["npc", "npcstd"]
        group = "group";
        if variant == "npcstd"
            group = "group_npcstd";
        end
        summary_file = fullfile(folder, "wscv", group, sprintf("%s_summary_rad%d_n%d.csv", variant, cfg.radius, cfg.n_subjects));
        if ~isfile(summary_file)
            chk.holds(variant + ": summary written", false, summary_file);
            continue
        end
        T = readtable(summary_file, 'TextType', 'string');
        for fam = cfg.families
            row = T(T.channel == cfg.channel & T.family == fam, :);
            tag = variant + " " + fam + ": ";
            chk.equal(tag + "participants", row.n_subjects, cfg.n_subjects);
            n_null = shifts.n_null(shifts.family == fam);
            chk.equal(tag + "shifts used as null draws", row.n_null_draws, min(cfg.n_npc_draws, n_null));
            chk.info(tag + "centres tested", row.n_centers);
            chk.info(tag + "centres significant at FWE .05 / .01 / .001", [row.n_fwe05, row.n_fwe01, row.n_fwe001]);
            chk.info(tag + "FWE .05 threshold", row.maxstat_p95);
            if cfg.quick
                continue
            end
            chk.within(tag + "centres tested (about 1.85e5)", row.n_centers, 1.80e5, 1.90e5);
            pub = published(published.variant == variant & published.family == fam, :);
            chk.close(tag + "centres significant at FWE .05 vs published", row.n_fwe05, pub.n_centres, 'rel', cfg.tol.count_rel);
            chk.close(tag + "FWE .05 threshold vs published", row.maxstat_p95, pub.fwe05_threshold, 'rel', cfg.tol.threshold_rel);
        end
    end

    if cfg.quick
        chk.skip("comparison with the reference results folder", "quick mode uses another common mask and other participants");
    elseif ref_folder == ""
        chk.skip("comparison with the reference results folder", "reference.results_root not set");
    else
        compare_with_reference(chk, cfg, folder, ref_folder);
    end
    status = chk.finish();
end

function compare_with_reference(chk, cfg, folder, ref_folder)
% summaries, per-participant first level, group statistics and maps against the reference folder
    for variant = ["npc", "npcstd"]
        group = "group";
        if variant == "npcstd"
            group = "group_npcstd";
        end
        name = sprintf("%s_summary_rad%d_n%d.csv", variant, cfg.radius, cfg.n_subjects);
        if ~isfile(fullfile(ref_folder, "wscv", group, name))
            chk.skip(variant + " summary vs reference", name + " not in the reference folder");
            continue
        end
        mine = readtable(fullfile(folder, "wscv", group, name), 'TextType', 'string');
        ref = readtable(fullfile(ref_folder, "wscv", group, name), 'TextType', 'string');
        for fam = cfg.families
            a = mine(mine.channel == cfg.channel & mine.family == fam, :);
            b = ref(ref.channel == cfg.channel & ref.family == fam, :);
            tag = variant + " " + fam + ": ";
            chk.equal(tag + "centres tested vs reference", a.n_centers, b.n_centers);
            for col = ["n_fwe05", "n_fwe01", "n_fwe001"]
                chk.close(tag + col + " vs reference", a.(col), b.(col), 'rel', cfg.tol.count_rel, 'abs', 1);
            end
            chk.close(tag + "FWE .05 threshold vs reference", a.maxstat_p95, b.maxstat_p95, 'rel', cfg.tol.threshold_rel);
            chk.close(tag + "largest statistic vs reference", a.max_X2, b.max_X2, 'rel', cfg.tol.statistic_rel);

            test_dir = sprintf("temporal_null_firstlevel_%s_%s_rad%d_ch_%s", variant, fam, cfg.radius, cfg.channel);
            s_mine = load(fullfile(folder, "wscv", group, test_dir, "npc_stats.mat"), 'X_obs', 'maxstat', 'center_indices');
            s_ref = load(fullfile(ref_folder, "wscv", group, test_dir, "npc_stats.mat"), 'X_obs', 'maxstat', 'center_indices');
            [common, ia, ib] = intersect(s_mine.center_indices(:), s_ref.center_indices(:));
            chk.equal(tag + "same centres as the reference", numel(common), numel(s_ref.center_indices));
            chk.close(tag + "statistic of every centre vs reference", s_mine.X_obs(ia), s_ref.X_obs(ib), ...
                'rel', cfg.tol.statistic_rel, 'abs', 1e-3);
            chk.close(tag + "maximum of every null draw vs reference", s_mine.maxstat(:), s_ref.maxstat(:), ...
                'rel', cfg.tol.statistic_rel, 'abs', 1e-3);
            repl_compare_maps(chk, cfg, fullfile(folder, "wscv", group, test_dir), ...
                fullfile(ref_folder, "wscv", group, test_dir), variant + " " + fam);
        end
    end

    % first level of each participant
    mine_dir = fullfile(folder, "wscv", "temporal_null_firstlevel");
    subjects = string({dir(fullfile(mine_dir, "sub-*")).name});
    for fam = cfg.families
        worst = struct('corr_full', 0, 'corr_res_real', 0, 'z_parametric', 0);
        n_p_differ = 0;
        n_total = 0;
        for sub = subjects
            file = sprintf("stats_%s_rad%d_ch_%s.mat", fam, cfg.radius, cfg.channel);
            a = load(fullfile(mine_dir, sub, file));
            b = load(fullfile(ref_folder, "wscv", "temporal_null_firstlevel", sub, file));
            [~, ia, ib] = intersect(a.center_indices(:), b.center_indices(:));
            for name = string(fieldnames(worst))'
                worst.(name) = max(worst.(name), max(abs(double(a.(name)(ia)) - double(b.(name)(ib)))));
            end
            n_p_differ = n_p_differ + nnz(abs(double(a.pval(ia)) - double(b.pval(ib))) > 1e-9);
            n_total = n_total + numel(ia);
        end
        tag = fam + ": ";
        chk.close(tag + "corr_full of the participants vs reference (largest difference)", worst.corr_full, 0, 'abs', 1e-5);
        chk.close(tag + "corr_res of the participants vs reference (largest difference)", worst.corr_res_real, 0, 'abs', 1e-5);
        chk.close(tag + "z of the participants vs reference (largest difference)", worst.z_parametric, 0, 'abs', 1e-2);
        chk.info(tag + "participant-level rank p different from the reference", n_p_differ / n_total);
    end
end
