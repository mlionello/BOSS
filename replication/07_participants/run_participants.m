function status = run_participants()
% 07_participants: contribution of the individual participants to the maps of the seed (Results 3.7, Table 11, Figure 8):
% seed locking at the real alignment and at every circular shift, the map-wide shift test, and the aggregated tables;
% the comparisons across seeds (carriers, seed x family interactions) need two seeds and are not run here
% REPL_SOURCE=reference (or REPL_RESULTS=<folder>) reads a reference results folder, nothing is written there
% REPL_STAGE=seeds copies the seed time series of reference.seed_series_dir, so no image is read; REPL_STAGE=qc the
% voxel quality control of reference.voxel_qc_dir
    cfg = repl_config();
    ws = repl_workspace(cfg);
    out_dir = fullfile(cfg.out_dir, '07_participants');
    chk = repl_checks("07_participants", out_dir);
    global commonmask_path;

    asked_seeds = repl_stage_env(cfg, ws, "seeds");
    asked_qc = repl_stage_env(cfg, ws, "qc");
    % seed time series copied from the reference by an earlier run are extracted again from the images; the quality
    % control is the one of 04_voxel_exclusion
    repl_staged(ws, "drop", "voxel_qc/seeds", cfg, asked_seeds || asked_qc);
    if repl_staged(ws, "has", "voxel_qc") && ~asked_qc
        chk.info("voxel quality control", "copied from the reference by an earlier run, 04_voxel_exclusion computes it from the images");
    end
    folder = repl_results_folder(cfg, ws);
    fprintf("results folder %s\n", folder);
    repl_common_mask(ws, folder, "COMMON_MASK.mat");

    % seed time series of every participant (one image read at a time)
    seed_dir = fullfile(ws.qc_dir, 'seeds');
    if ~isfile(fullfile(seed_dir, 'seeds.mat'))
        repl_need(ws, "derivatives", "07_participants (seed time series)");
        extract_seed_ts(folder, 'seed_names', cfg.seed_name, 'out_dir', seed_dir);
    end

    % shares and leave-one-out counts use the maps after the voxel exclusion when they exist
    group_mask = "";
    masked = dir(fullfile(folder, "wscv", "group_masked", extractBefore(cfg.mask_rule, "@") + "_k*"));
    if isscalar(masked) && isfolder(fullfile(folder, "wscv", "group_masked_npcstd", masked.name))
        group_mask = string(masked.name);
    end
    used = group_mask;
    if used == ""
        used = "none";
    end
    chk.info("masked maps used for the shares", used);

    locking_dir = fullfile(out_dir, 'seed_locking');
    design_dir = "";
    if ~ismember("stim_timing", ws.missing)
        design_dir = string(fullfile(ws.data_dir, 'stimuli', '1D'));
    end
    seed_locking(folder, 'families', cfg.families, 'channels', cfg.channel, 'radius', cfg.radius, 'seed_dir', seed_dir, ...
        'common_mask_file', commonmask_path + ".mat", 'qc_dir', ws.qc_dir, 'design_dir', design_dir, ...
        'out_root', locking_dir, 'group_mask', group_mask);
    mapwide_dir = fullfile(out_dir, 'mapwide_shift');
    mapwide_shift_test(folder, 'families', cfg.families, 'channels', cfg.channel, 'radius', cfg.radius, 'out_root', mapwide_dir);

    try
        participant_influence(folder, 'seed_locking_dirs', string(locking_dir), 'radius', cfg.radius, ...
            'out_dir', fullfile(out_dir, 'participant_influence'));
        chk.holds("participant_influence runs on the folder", true);
    catch err
        chk.holds("participant_influence runs on the folder", false, err.message);
    end

    if cfg.quick
        chk.skip("tables vs published", "quick mode: the participants are not those of the published tables");
        status = chk.finish();
        return
    end

    % published rows of the right TPOJ1 seed (primary voxel exclusion for the shares), compared column by column
    ref = cfg.reference_dir;
    mask_columns = ["n_npc", "n_npcstd", "top_share_npc", "top_share_npcstd", "rho_share_npc_zlock", "rho_share_npcstd_zlock", ...
        "kept_without_named_npc", "kept_without_named_npcstd", "rho_loss_npc_zlock", "rho_loss_npcstd_zlock", ...
        "top_dev_z_npc", "top_dev_others_z_npc", "top_dev_null_sd_ratio_npc", "top_dev_z_others_sd_npc", ...
        "rho_share_npc_zmaploc", "rho_share_npc_zmapscale", "rho_share_npc_qc_median_log_sd", "rho_share_npc_qc_iqr_log_sd", ...
        "rho_share_npc_qc_flag_rate", "rho_share_npcstd_zmaploc", "rho_share_npcstd_zmapscale", ...
        "rho_share_npcstd_qc_median_log_sd", "rho_share_npcstd_qc_iqr_log_sd", "rho_share_npcstd_qc_flag_rate"];
    participant_mask_columns = ["share_npc", "loss_npc", "share_npcstd", "loss_npcstd", "dev_z_npc", "dev_others_z_npc", ...
        "dev_null_sd_ratio_npc", "dev_z_others_sd_npc"];
    skip_summary = "seed";
    skip_participants = "seed";
    if group_mask ~= "fdr0.05_k5"
        skip_summary = [skip_summary, mask_columns];
        skip_participants = [skip_participants, participant_mask_columns];
        chk.info("columns that depend on the voxel exclusion", "not compared: the maps of 04_voxel_exclusion (fdr0.05_k5) are missing");
    end
    tables = {
        "seed locking: summary", "seed_locking_summary.csv", locking_dir, "seed_locking_summary_rad%d_n%d.csv", ["channel", "family"], skip_summary
        "seed locking: participants", "seed_locking_participants.csv", locking_dir, "seed_locking_participants_rad%d_n%d.csv", ["channel", "family", "subject"], skip_participants
        "map-wide shift: summary", "mapwide_shift_summary.csv", mapwide_dir, "mapwide_shift_summary_rad%d_n%d.csv", ["channel", "family"], "seed"
        "map-wide shift: participants", "mapwide_shift_participants.csv", mapwide_dir, "mapwide_shift_participants_rad%d_n%d.csv", ["channel", "family", "subject"], "seed"
        };
    for r = 1:size(tables, 1)
        [name, pub_file, dir_of, pattern, keys, skip] = tables{r, :};
        mine_file = fullfile(dir_of, sprintf(pattern, cfg.radius, cfg.n_subjects));
        if ~isfile(mine_file)
            chk.holds(name + " written", false, mine_file);
            continue
        end
        mine = readtable(mine_file, 'TextType', 'string');
        pub = readtable(fullfile(ref, pub_file), 'TextType', 'string');
        % the published Holm columns adjust over the 14 maps of the published folder, here over the maps tested
        names = string(pub.Properties.VariableNames);
        for col = names(startsWith(names, "p_") & endsWith(names, "_holm") & ismember(erase(names, "_holm"), names))
            pub.(col) = holm_adjust(pub.(erase(col, "_holm")));
        end
        bad = repl_compare_tables(mine, pub, keys, 'skip', skip);
        chk.holds(name + " equal to the published rows", isempty(bad), "differs in " + strjoin(bad, ", "));
    end
    design_file = fullfile(locking_dir, "seed_locking_design_position.csv");
    if isfile(design_file)
        bad = repl_compare_tables(readtable(design_file, 'TextType', 'string'), ...
            readtable(fullfile(ref, 'seed_locking_design_position.csv'), 'TextType', 'string'), ["family", "regressor"], 'abs', 1e-6);
        chk.holds("design check (excerpt profiles vs position) equal to the published rows", isempty(bad), "differs in " + strjoin(bad, ", "));
    else
        chk.skip("design check", "inputs.stim_timing not available");
    end
    status = chk.finish();
end

function q = holm_adjust(p)
% Holm's step-down adjusted p-values
    m = numel(p);
    [ps, order] = sort(p(:));
    adj = min(1, cummax((m - (1:m)' + 1) .* ps));
    q = nan(m, 1);
    q(order) = adj;
end
