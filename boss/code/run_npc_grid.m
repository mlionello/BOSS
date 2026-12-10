function results = run_npc_grid(opts)
% npc and npcstd for every seed and target model, through run_npc_analysis
% opts.dry_run only lists the plan
arguments
    opts.seeds (1,:) string = ["A1", "TPOJ1", "amygdala", "a24"]
    opts.models (1,:) string {mustBeMember(opts.models, ["pca2sphere", "mean2mean"])} = ["pca2sphere", "mean2mean"]
    opts.tag (1,1) string = "fam2"
    opts.families (1,:) string = ["ac_loudness", "ac_spectral", "ac_rhythmic_res", ...
        "emo_rated", "emo_predicted", "emo_rated_res", "emo_predicted_res"]
    opts.n_npc_draws (1,1) double {mustBeInteger, mustBePositive} = 5000
    opts.run_masked_group_tests (1,1) logical = true
    opts.n_subjects (1,1) double {mustBeInteger, mustBePositive} = 25
    opts.radius (1,1) double = 1
    opts.padding (1,1) double = 1
    opts.cpus (1,1) double = 4
    opts.dry_run (1,1) logical = false
    opts.recompute_group_tests (1,1) logical = false
end

    addpath('../');
    constants();
    global res_path feature_list;

    roi1_of = containers.Map(["A1", "TPOJ1", "amygdala", "a24"], ...
        ["hcp:A1_ROI", "hcp:TPOJ1_ROI", "sub:amygdala", "hcp:a24_ROI"]);
    unknown_seeds = opts.seeds(~isKey(roi1_of, cellstr(opts.seeds)));
    if ~isempty(unknown_seeds)
        error("unknown seed(s) [%s]; known: [%s].", ...
            strjoin(unknown_seeds, ", "), strjoin(string(roi1_of.keys()), ", "));
    end
    feature_list_now = reshape(string(feature_list), 1, []);

    % plan: one row per seed and model
    n = numel(opts.seeds) * numel(opts.models);
    seed_col = strings(n, 1);
    roi1_col = strings(n, 1);
    model_col = strings(n, 1);
    seed_name_col = strings(n, 1);
    folder_col = strings(n, 1);
    row = 0;
    for seed = opts.seeds
        for model = opts.models
            row = row + 1;
            seed_name = seed + "_" + opts.tag;
            folder = newest_folder(res_path, "_" + seed_name + "_WSCV_" + model);
            if folder == ""
                missing = setdiff(opts.families, feature_list_now);
                if ~isempty(missing)
                    error("%s x %s needs a new results folder, whose params.mat would come from constants.m's " + ...
                        "feature_list, which lacks [%s]. Add them to feature_list first.", seed, model, strjoin(missing, ", "));
                end
                folder_col(row) = "new";
            else
                s = load(fullfile(res_path, folder, "params.mat"), 'params');
                missing = setdiff(opts.families, string(s.params.feature_names));
                if ~isempty(missing)
                    error("%s x %s would resume %s, whose params.mat lacks [%s]. Use another opts.tag for a new folder.", ...
                        seed, model, folder, strjoin(missing, ", "));
                end
                folder_col(row) = folder;
            end
            seed_col(row) = seed;
            roi1_col(row) = roi1_of(char(seed));
            model_col(row) = model;
            seed_name_col(row) = seed_name;
        end
    end
    results = table(seed_col, roi1_col, model_col, seed_name_col, folder_col, ...
        'VariableNames', {'seed', 'roi1_pattern', 'model', 'seed_name', 'folder'});
    fprintf("families [%s], %d null draws, npc + npcstd, masked tests %d\n", ...
        strjoin(opts.families, ", "), opts.n_npc_draws, opts.run_masked_group_tests);
    disp(results);
    if opts.dry_run
        return
    end

    results.output_folder = strings(n, 1);
    results.status = strings(n, 1);
    for row = 1:n
        fprintf("\n%s x %s (%d/%d), started %s\n", results.seed(row), results.model(row), ...
            row, n, datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));
        try
            results.output_folder(row) = run_npc_analysis(results.roi1_pattern(row), results.seed_name(row), "", ...
                'target_model', results.model(row), 'families', opts.families, 'n_npc_draws', opts.n_npc_draws, ...
                'run_npcstd', true, 'run_masked_group_tests', opts.run_masked_group_tests, 'n_subjects', opts.n_subjects, ...
                'radius', opts.radius, 'padding', opts.padding, 'cpus', opts.cpus, ...
                'recompute_group_tests', opts.recompute_group_tests);
            results.status(row) = "ok";
        catch ME
            warning("%s x %s failed: %s", results.seed(row), results.model(row), ME.message);
            results.status(row) = "failed: " + string(ME.message);
        end
    end

    fprintf("\nDone, the summaries are in wscv/group and wscv/group_npcstd of each folder\n");
    disp(results(:, ["seed", "model", "output_folder", "status"]));
end

function folder = newest_folder(res_path, suffix_folder)
% newest results folder ending with suffix_folder
    matches = dir(fullfile(res_path, "*" + suffix_folder));
    matches = matches([matches.isdir]);
    folder = "";
    if ~isempty(matches)
        [~, order] = sort([matches.datenum], 'descend');
        folder = string(matches(order(1)).name);
    end
end
