function output_folder = run_npc_analysis(roi1_pattern, seed_name, checkpoint, opts)
% npc analysis of one seed: results folder (made with main if missing), first
% level of the temporal null, group tests and the masked tests
arguments
    roi1_pattern (1,1) string = "hcp:A1_ROI"
    seed_name (1,1) string = "A1"
    checkpoint (1,1) string = ""
    opts.radius (1,1) double = 1
    opts.padding (1,1) double = 1
    opts.cpus (1,1) double = 4
    opts.target_model (1,1) string {mustBeMember(opts.target_model, ["pca2sphere", "mean2mean"])} = "pca2sphere"
    opts.n_subjects (1,1) double {mustBeInteger, mustBePositive} = 25
    opts.channels (1,:) string {mustBeMember(opts.channels, ["left", "right"])} = ["left", "right"]
    opts.families (1,:) string = strings(1, 0)
    opts.null_type (1,1) string {mustBeMember(opts.null_type, "circshift")} = "circshift"
    opts.n_npc_draws (1,1) double {mustBeInteger, mustBePositive} = 1000
    opts.chunk_size (1,1) double {mustBeInteger, mustBePositive} = 5000
    opts.max_batch_bytes (1,1) double {mustBePositive} = 1e9
    opts.run_masked_group_tests (1,1) logical = false
    opts.mask_criteria (1,:) string = strings(1, 0)
    opts.run_npcstd (1,1) logical = false
    opts.npcstd_n_centers (1,1) double {mustBeInteger, mustBePositive} = 10000
    opts.recompute_group_tests (1,1) logical = false
end

    addpath('../');
    constants();
    global res_path feature_list pkg_folder;
    addpath(fullfile(pkg_folder, 'code'), fullfile(pkg_folder, 'code', 'utils'), fullfile(pkg_folder, 'code', 'core'), ...
        fullfile(pkg_folder, 'code', 'extra'), fullfile(pkg_folder, 'code', 'searchlight'));
    maxNumCompThreads(opts.cpus);

    families = opts.families;
    if isempty(families)
        families = reshape(string(feature_list), 1, []);
    end

    model_class = containers.Map(["pca2sphere", "mean2mean"], ...
        ["Searchlight_CanonCorr_pca2sphere", "Searchlight_Corr_mean2mean"]);
    model_class = string(model_class(char(opts.target_model)));
    suffix_folder = "_" + seed_name + "_WSCV_" + opts.target_model;  % one folder per seed and model
    if strlength(checkpoint) == 0
        matches = dir(fullfile(res_path, "*" + suffix_folder));
        matches = matches([matches.isdir]);
        if ~isempty(matches)
            [~, order] = sort([matches.datenum], 'descend');
            checkpoint = string(matches(order(1)).name);
        end
    elseif ~isfolder(fullfile(res_path, checkpoint))
        error("%s does not exist.", fullfile(res_path, checkpoint));
    end
    if strlength(checkpoint) > 0
        output_folder = string(fullfile(res_path, checkpoint));
    else
        output_folder = string(main([roi1_pattern], ["allbrain"], 'target_model', char(model_class), ...
            'cpus', opts.cpus, 'radius', opts.radius, 'padding', opts.padding, 'suffix_folder', suffix_folder, ...
            'setup_only', true));
    end
    fprintf("output_folder = %s (%s)\n", output_folder, model_class);

    temporal_null_firstlevel(output_folder, opts.radius, opts.channels, families, 'target_model', model_class, ...
        'n_subjects_default', opts.n_subjects, 'null_type', opts.null_type, 'n_npc_draws', opts.n_npc_draws, ...
        'run_npc_variant', true, ...
        'chunk_size', opts.chunk_size, 'max_batch_bytes', opts.max_batch_bytes, ...
        'run_npcstd_variant', opts.run_npcstd, 'npcstd_n_centers', opts.npcstd_n_centers);

    tag = null_tag(opts.null_type);
    group_dir = fullfile(output_folder, "wscv", "group");
    variants = "npc";
    if opts.run_npcstd
        variants(end + 1) = "npcstd";
    end
    % summary of the group results of each variant
    for variant = variants
        variant_dir = group_dir;
        if variant == "npcstd"
            variant_dir = fullfile(output_folder, "wscv", "group_npcstd");
        end
        rows = cell(0, 1);
        for ch = opts.channels
            for fam = families
                test_dir = fullfile(variant_dir, sprintf("temporal_null_firstlevel%s_%s_%s_rad%d_ch_%s", tag, variant, fam, ...
                    opts.radius, ch));
                s = load(fullfile(test_dir, "npc_stats.mat"));
                g = load(fullfile(group_dir, sprintf("temporal_null_firstlevel%s_stats_%s_rad%d_ch_%s.mat", tag, fam, opts.radius, ch)), ...
                    'subjects');
                rows{end + 1, 1} = table(ch, fam, numel(g.subjects), numel(s.X_obs), numel(s.maxstat), prctile(s.maxstat, 95), ...
                    nnz(s.fivecent), nnz(s.cent), nnz(s.mill), max(s.X_obs), min(s.pval_fwe), string(test_dir), ...
                    'VariableNames', ["channel", "family", "n_subjects", "n_centers", "n_null_draws", "maxstat_p95", ...
                    "n_fwe05", "n_fwe01", "n_fwe001", "max_X2", "min_p_fwe", "folder"]);
            end
        end
        summary = vertcat(rows{:});
        summary_file = fullfile(variant_dir, sprintf("%s_summary%s_rad%d_n%d.csv", variant, tag, opts.radius, ...
            summary.n_subjects(1)));
        writetable(summary, summary_file);
        disp(summary(:, 1:end - 1));
        fprintf("%s summary written to %s\n", variant, summary_file);
    end

    if opts.run_masked_group_tests
        for variant = variants
            masked_group_tests(output_folder, 'tests', "npc", 'criteria', opts.mask_criteria, 'radius', opts.radius, ...
                'channels', opts.channels, 'families', families, 'null_type', opts.null_type, 'npc_variant', variant, ...
                'skip_if_current', ~opts.recompute_group_tests);
        end
    end

end
