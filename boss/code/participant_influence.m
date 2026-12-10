function numbers = participant_influence(folders, opts)
% tables and numbers of the participant influence analysis, from the
% seed_locking outputs of each folder
arguments
    folders (1,:) string
    opts.seed_locking_dirs (1,:) string = strings(1, 0)
    opts.radius (1,1) double = 1
    opts.min_centres (1,1) double = 100
    opts.out_dir (1,1) string = "../npc/participant_influence"
    opts.example (1,4) string = ["TPOJ1", "pca2sphere", "R", "emo_rated"]
    opts.example_subject (1,1) string = ""
    opts.component_family (1,1) string = "emo_rated"
    opts.replication_groups (1,:) cell = {{"A1", "pca2sphere", "", ["ac_loudness", "ac_spectral", "ac_rhythmic_res", ...
        "emo_predicted"]}, {"TPOJ1", "pca2sphere", "R", ["emo_rated", "emo_rated_res"]}, ...
        {"amygdala", "pca2sphere", "", ["emo_rated", "emo_rated_res"]}, ...
        {"a24", "pca2sphere", "", ["emo_rated", "emo_rated_res"]}, ...
        {"A1", "mean2mean", "", ["ac_loudness", "ac_spectral", "ac_rhythmic_res", "emo_predicted"]}, ...
        {"TPOJ1", "mean2mean", "R", ["emo_rated", "emo_rated_res"]}, ...
        {"amygdala", "mean2mean", "", ["emo_rated", "emo_rated_res"]}, ...
        {"a24", "mean2mean", "", ["emo_rated", "emo_rated_res"]}}
    opts.qc_groups (1,:) cell = {{"", "", "", ["emo_rated", "emo_rated_res"]}, {"A1", "", "", ["ac_loudness", "emo_predicted"]}}
end
    if isempty(opts.seed_locking_dirs)
        opts.seed_locking_dirs = strings(1, numel(folders));
    end
    if numel(opts.seed_locking_dirs) ~= numel(folders)
        error("%d folders, %d seed_locking_dirs.", numel(folders), numel(opts.seed_locking_dirs));
    end

    % summary and participants table of each folder
    maps = cell(1, numel(folders));
    parts = cell(1, numel(folders));
    design = cell(1, numel(folders));
    for k = 1:numel(folders)
        d = opts.seed_locking_dirs(k);
        if strlength(d) == 0
            d = fullfile(resolve_folder(folders(k)), "wscv", "seed_locking");
        end
        sum_file = latest(d, sprintf("seed_locking_summary_rad%d_n*.csv", opts.radius));
        par_file = strrep(sum_file, "seed_locking_summary_", "seed_locking_participants_");
        M = readtable(sum_file, 'TextType', 'string');
        P = readtable(par_file, 'TextType', 'string');
        M.seed_region = arrayfun(@region_of, M.seed);
        M.hemi = extractAfter(M.seed, strlength(M.seed) - 1);
        M.folder = repmat(folder_name(folders(k)), height(M), 1);
        M.seed_locking_dir = repmat(string(d), height(M), 1);
        key = M(:, ["seed", "channel", "family", "model", "seed_region", "hemi"]);
        P = innerjoin(P, key, 'Keys', ["seed", "channel", "family"]);
        maps{k} = M;
        parts{k} = P;
        design_file = fullfile(d, "seed_locking_design_position.csv");
        if isfile(design_file)
            design{k} = readtable(design_file, 'TextType', 'string');
        end
    end
    M = vertcat_union(maps);
    P = vertcat_union(parts);
    nb_sub = max(M.n_subjects);
    has_design = ~cellfun(@isempty, design);
    D = table();
    if any(has_design)
        D = design{find(has_design, 1)};
        for k = find(has_design)
            if height(design{k}) ~= height(D) || any(design{k}.family ~= D.family) || ...
                    max(abs(design{k}{:, vartype('numeric')} - D{:, vartype('numeric')}), [], 'all') > 1e-12
                warning("%s: its design check differs from the first folder's (other regressors?).", ...
                    folders(k));
            end
        end
    end

    if ~isfolder(opts.out_dir)
        mkdir(opts.out_dir);
    end
    writetable(M, fullfile(opts.out_dir, "participant_influence_maps.csv"));
    writetable(P, fullfile(opts.out_dir, "participant_influence_participants.csv"));
    if ~isempty(D)
        writetable(D, fullfile(opts.out_dir, "participant_influence_design_position.csv"));
    end

    % the numbers of the results: quantity, statistic, selection, value, n
    rows = cell(0, 5);
    big = M.n_npc >= opts.min_centres;
    big_std = M.n_npcstd >= opts.min_centres;
    sel_big = sprintf("maps with >= %d npc centres", opts.min_centres);
    sel_big_std = sprintf("maps with >= %d npcstd centres", opts.min_centres);

    err = max(M.x_obs_err_npc, M.x_obs_err_npcstd);
    rows = add_row(rows, "x_obs_err", "max", "all maps", max(err), nnz(isfinite(err)));
    for q = ["dev_z", "dev_others_z", "dev_null_sd_ratio", "dev_z_others_sd"]
        rows = add_spread(rows, "top_" + q, sel_big, M.("top_" + q + "_npc")(big), ["min", "median", "max"]);
    end
    top3 = top_participants(P, M(big, :), 3);
    for q = ["dev_z", "dev_null_sd_ratio"]
        rows = add_spread(rows, "top3_" + q, sel_big + ", three largest shares", top3.(q + "_npc"), ["min", "median", "max"]);
    end
    rows = add_spread(rows, "rho_share_zmapscale", sel_big, M.rho_share_npc_zmapscale(big), ["median", "p10", "p90"]);
    rows = add_spread(rows, "rho_share_zmaploc", sel_big, M.rho_share_npc_zmaploc(big), ["median", "p10", "p90"]);
    rated = big & ismember(M.family, ["emo_rated", "emo_rated_res"]) & ismember(M.seed_region, ["TPOJ1", "amygdala", "a24"]);
    rows = add_spread(rows, "rho_share_zmaploc", sel_big + ", rated emotion (+ beyond acoustics), TPOJ1, amygdala and a24", ...
        M.rho_share_npc_zmaploc(rated), ["min", "max"]);
    for model = unique(P.model)'
        r = P.rho_draws_scale(P.model == model);
        rows = add_spread(rows, "rho_draws_scale", "all participant maps, " + model, r, ["median", "min"]);
        rows = add_row(rows, "rho_draws_scale", "n_positive", "all participant maps, " + model, nnz(r > 0), nnz(isfinite(r)));
        rows = add_spread(rows, "rho_draws_loc", "all participant maps, " + model, P.rho_draws_loc(P.model == model), "median");
    end
    rows = add_spread(rows, "rho_share_zlock", sel_big, M.rho_share_npc_zlock(big), ["median", "p10", "p90"]);
    for v = ["npc", "npcstd"]
        b = big;
        sel = sel_big;
        if v == "npcstd"
            b = big_std;
            sel = sel_big_std;
        end
        rank = M.("named_lock_rank_" + v)(b);
        rows = add_row(rows, "named_rank1_" + v, "count", sel, nnz(rank == 1), numel(rank));
        rows = add_row(rows, "named_top3_" + v, "count", sel, nnz(rank <= 3), numel(rank));
        rows = add_row(rows, "named_rank1_" + v, "expected_share", "unrelated", 1 / nb_sub, nb_sub);
        rows = add_row(rows, "named_top3_" + v, "expected_share", "unrelated", 3 / nb_sub, nb_sub);
        rows = add_spread(rows, "rho_loss_zlock_" + v, sel, M.("rho_loss_" + v + "_zlock")(b), ["median", "p25", "p75"]);
        rows = add_spread(rows, "rank_named_" + v, sel, rank, "median");
    end
    models = unique(M.model, 'stable')';
    models = [models(models == "pca2sphere"), models(models ~= "pca2sphere")];
    for model = models
        comp = M(M.family == opts.component_family & M.model == model, :);
        for i = 1:height(comp)
            sel = comp.seed_region(i) + " " + comp.hemi(i) + ", " + model + ", " + opts.component_family;
            rows = add_row(rows, "n_sig", "count", sel, comp.n_sig(i), comp.n_subjects(i));
            for a = 1:comp.k(i)
                rows = add_row(rows, "n_sig_reg" + a, "count", sel, comp.("n_sig_reg" + a)(i), comp.n_subjects(i));
            end
        end
    end
    for g = opts.replication_groups
        [in, sel] = select(M, g{1});
        rows = add_spread(rows, "n_sig_x", sel, M.n_sig_x(in), ["min", "max"]);
        rows = add_spread(rows, "p_group_x", sel, M.p_group_x(in), ["min", "max"]);
        t3 = top_participants(P, M(in & M.n_npc > 0, :), 3);
        rows = add_row(rows, "top3_replicate", "count", sel + ", three largest npc shares", nnz(t3.p_x < 0.05), height(t3));
        t1 = top_participants(P, M(in & M.n_npc > 0, :), 1);
        rows = add_row(rows, "top1_replicate", "count", sel + ", largest npc share", nnz(t1.p_x < 0.05), height(t1));
    end
    rows = add_row(rows, "n_sig_x", "expected", "per map, alpha 0.05", 0.05 * nb_sub, nb_sub);
    for g = opts.qc_groups
        [in, sel] = select(M, g{1});
        in = in & big;
        for q = ["median_log_sd", "iqr_log_sd", "flag_rate"]
            rows = add_spread(rows, "rho_share_qc_" + q, sel + ", " + sel_big, M.("rho_share_npc_qc_" + q)(in), ["min", "max", "max_abs"]);
        end
    end
    if ~isempty(D)
        Dc = D(D.family == opts.component_family, :);
        for i = 1:height(Dc)
            sel = opts.component_family + " regressor " + Dc.regressor(i);
            for r = 1:2
                rows = add_row(rows, "rho_position_run" + r, "value", sel, Dc.("rho_position_run" + r)(i), NaN);
            end
            rows = add_row(rows, "r_profile_runs", "value", sel, Dc.r_profile_runs(i), NaN);
        end
    end
    numbers = cell2table(rows, 'VariableNames', ["quantity", "statistic", "selection", "value", "n"]);
    writetable(numbers, fullfile(opts.out_dir, "participant_influence_numbers.csv"));

    % panel tables of the figure: an example map and an example participant
    ex = M.seed_region == opts.example(1) & M.model == opts.example(2) & M.hemi == opts.example(3) & ...
        M.family == opts.example(4);
    if nnz(ex) ~= 1
        error("%d maps match the example %s.", nnz(ex), strjoin(opts.example, " "));
    end
    m = M(ex, :);
    sub = opts.example_subject;
    if strlength(sub) == 0
        sub = m.top_subject_npc;
    end
    S = load(fullfile(m.seed_locking_dir, sprintf("seed_locking_%s_rad%d_ch_%s.mat", m.family, opts.radius, m.channel)), ...
        'subjects', 'z', 'map_link');
    i = find(string(S.subjects) == sub, 1);
    if isempty(i) || isempty(S.map_link.draws)
        error("no per-draw map values for %s in the example map (rerun seed_locking with 'link_maps').", sub);
    end
    L = S.map_link;
    nb_d = numel(L.draws);
    A = table([0; L.draws(:)], [1; zeros(nb_d, 1)], [S.z(i); double(L.lock_z_draws(:, i))], ...
        [L.scale_obs(i); double(L.scale_draws(:, i))], [L.loc_obs(i); double(L.loc_draws(:, i))], ...
        'VariableNames', ["shift", "real", "seed_locking_z", "map_spread", "map_median"]);
    A = [repmat(m(:, ["seed_region", "hemi", "model", "family"]), height(A), 1), ...
        table(repmat(sub, height(A), 1), 'VariableNames', "subject"), A];
    writetable(A, fullfile(opts.out_dir, "panel_a_shifts.csv"));
    B = P(P.seed == m.seed & P.model == m.model & P.family == m.family, ...
        ["seed_region", "hemi", "model", "family", "subject", "z_lock", "share_npc"]);
    B = renamevars(B, ["z_lock", "share_npc"], ["seed_locking_z", "share"]);
    writetable(B, fullfile(opts.out_dir, "panel_b_participants.csv"));
    fprintf("%d maps (%d with >= %d npc centres, %d npcstd) from %d folders -> %s\n", height(M), nnz(big), ...
        opts.min_centres, nnz(big_std), numel(folders), opts.out_dir);
end

function rows = add_row(rows, quantity, statistic, selection, value, n)
    rows(end + 1, :) = {string(quantity), string(statistic), string(selection), double(value), double(n)};
end

function rows = add_spread(rows, quantity, selection, x, stats)
    x = x(isfinite(x));
    for st = stats
        val = NaN;
        if ~isempty(x)
            switch st
                case "median", val = median(x);
                case "min", val = min(x);
                case "max", val = max(x);
                case "max_abs", val = max(abs(x));
                case "p10", val = prctile(x, 10);
                case "p90", val = prctile(x, 90);
                case "p25", val = prctile(x, 25);
                case "p75", val = prctile(x, 75);
            end
        end
        rows = add_row(rows, quantity, st, selection, val, numel(x));
    end
end

function [in, sel] = select(M, g)
% maps of a group g = {seed region, model, hemisphere, families}, "" for any
    in = ismember(M.family, g{4});
    parts = strings(1, 0);
    names = ["seed_region", "model", "hemi"];
    for j = 1:3
        if strlength(g{j}) > 0
            in = in & M.(names(j)) == g{j};
            parts(end + 1) = g{j};
        end
    end
    sel = strjoin([parts, strjoin(g{4}, "/")], ", ");
end

function T = top_participants(P, maps, n)
% the n participants with the largest share of each map
    rows = cell(height(maps), 1);
    for i = 1:height(maps)
        r = P(P.seed == maps.seed(i) & P.model == maps.model(i) & P.family == maps.family(i), :);
        [~, o] = sort(r.share_npc, 'descend', 'MissingPlacement', 'last');
        rows{i} = r(o(1:min(n, height(r))), :);
    end
    T = vertcat(rows{:});
    if isempty(T)
        T = P([], :);
    end
end

function T = vertcat_union(tables)
% vertcat of tables with different columns, the missing ones are "" or NaN
    names = strings(1, 0);
    for k = 1:numel(tables)
        names = [names, setdiff(string(tables{k}.Properties.VariableNames), names, 'stable')];
    end
    for k = 1:numel(tables)
        missing = setdiff(names, string(tables{k}.Properties.VariableNames), 'stable');
        for name = missing
            j = find(cellfun(@(t) ismember(name, string(t.Properties.VariableNames)), tables), 1);
            if isstring(tables{j}.(name))
                tables{k}.(name) = repmat("", height(tables{k}), 1);
            else
                tables{k}.(name) = nan(height(tables{k}), 1);
            end
        end
        tables{k} = tables{k}(:, names);
    end
    T = vertcat(tables{:});
end

function f = latest(d, pattern)
% summary csv with the most subjects
    found = dir(fullfile(d, pattern));
    if isempty(found)
        error("no %s in %s: run seed_locking first.", pattern, d);
    end
    n = cellfun(@(s) str2double(regexp(s, '_n(\d+)\.csv$', 'tokens', 'once')), {found.name});
    [~, j] = max(n);
    if numel(found) > 1
        fprintf("%s holds several subject counts, using n = %d\n", d, n(j));
    end
    f = string(fullfile(d, found(j).name));
end

function r = region_of(seed)
    r = extractBefore(seed, "_");
    if ismissing(r)
        r = seed;
    end
end

function name = folder_name(folder)
    [~, base, ext] = fileparts(regexprep(folder, '[/\\]+$', ''));
    name = string(base) + string(ext);
end

function folder = resolve_folder(folder)
    if ~isfolder(folder)
        addpath('../');
        constants();
        global res_path;
        folder = string(fullfile(res_path, folder));
    end
end
