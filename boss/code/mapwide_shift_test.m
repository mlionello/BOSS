function summary = mapwide_shift_test(folder, opts)
% does aligning a family shift or widen the whole map of each participant?
% uses the median and spread of the map stored in the npcstd accumulators
arguments
    folder (1,1) string
    opts.families (1,:) string = strings(1, 0)
    opts.channels (1,:) string {mustBeMember(opts.channels, ["left", "right"])} = ["left", "right"]
    opts.radius (1,1) double = 1
    opts.alpha (1,1) double = 0.05
    opts.out_root (1,1) string = ""
end
    addpath('../');
    constants();
    global res_path pkg_folder;
    addpath(fullfile(pkg_folder, 'code', 'utils'));
    folder =resolve_folder(folder, res_path);
    params = getfield(load(fullfile(folder, "params.mat"), 'params'), 'params');
    model = string(params.target_model);
    if contains(model, "pca2sphere")
        model = "pca2sphere";
    elseif contains(model, "mean2mean")
        model = "mean2mean";
    end
    radius = opts.radius;
    first_dir = fullfile(folder, "wscv", "temporal_null_firstlevel");
    acc_file = @(fam, ch) fullfile(first_dir, sprintf("npcstd_%s_rad%d_ch_%s.mat", fam, radius, ch));
    families = opts.families;
    if isempty(families)
        families = reshape(string(params.feature_names), 1, []);
        has = arrayfun(@(f) all(arrayfun(@(ch) isfile(acc_file(f, ch)), opts.channels)), families);
        if ~any(has)
            error("%s holds no npcstd accumulators for radius %g.", folder, radius);
        end
        if any(~has)
            fprintf("no npcstd accumulators for [%s], left out\n", strjoin(families(~has), ", "));
        end
        families = families(has);
    end

    rows = cell(0, 1);
    parts = cell(0, 1);
    subjects_ref = strings(1, 0);
    for ch = opts.channels
        seed = seed_label(folder, ch);
        for fam = families
            file = acc_file(fam, ch);
            if ~isfile(file)
                error("no %s.", file);
            end
            A = load(file, 'subjects', 'std_loc_obs', 'std_scale_obs', 'std_loc_draws', 'std_scale_draws', 'draws');
            subjects = reshape(string(A.subjects), 1, []);
            if isempty(subjects_ref)
                subjects_ref = subjects;
            elseif ~isequal(sort(subjects), sort(subjects_ref))
                error("%s holds other subjects than the folder's other accumulators.", file);
            end
            n = numel(subjects);
            J = numel(A.draws);
            if ~isequal(size(A.std_loc_draws), [J, n]) || ~isequal(size(A.std_scale_draws), [J, n]) || ...
                    numel(A.std_loc_obs) ~= n || numel(A.std_scale_obs) ~= n || n == J
                error("%s: %d subjects, %d draws, but the stored arrays do not match.", file, n, J);
            end
            % M(1): real alignment, M(2): shifts, one row per subject
            M = struct('loc', {double(A.std_loc_obs(:)), double(A.std_loc_draws)'}, ...
                'scale', {double(A.std_scale_obs(:)), double(A.std_scale_draws)'});
            out = struct();
            P = table(repmat(seed, n, 1), repmat(ch, n, 1), repmat(fam, n, 1), subjects(:), ...
                'VariableNames', ["seed", "channel", "family", "subject"]);
            for q = ["loc", "scale"]
                obs = M(1).(q);
                dr = M(2).(q);
                % rank p-value among the shifts, and z against them
                p = (1 + sum(dr >= obs, 2)) / (J + 1);
                z = (obs - mean(dr, 2)) ./ std(dr, 0, 2);
                % group: mean over subjects, ranked among the same shifts of all of them
                g_obs = mean(obs);
                g_dr = mean(dr, 1);
                [prev_map, prev_hpdi, nb_sig] = bayesian_prevalence(p, opts.alpha);
                out.("mean_" + q + "_obs") = g_obs;
                out.("mean_" + q + "_draws") = mean(g_dr);
                out.("z_group_" + q) = (g_obs - mean(g_dr)) / std(g_dr);
                out.("p_group_" + q) = (1 + sum(g_dr >= g_obs)) / (J + 1);
                out.("n_sig_" + q) = nb_sig;
                out.("n_holm_" + q) = holm_count(p, opts.alpha);
                out.("prevalence_" + q + "_map") = prev_map;
                out.("prevalence_" + q + "_lo") = prev_hpdi(1);
                out.("prevalence_" + q + "_hi") = prev_hpdi(2);
                P.(q + "_obs") = obs;
                P.("z_" + q) = z;
                P.("p_" + q) = p;
            end
            head = table(seed, ch, fam, model, n, J, 'VariableNames', ["seed", "channel", "family", "model", ...
                "n_subjects", "n_draws"]);
            rows{end + 1, 1} = [head, struct2table(out)];
            parts{end + 1, 1} = P;
            fprintf("%s %s: shift %d/%d participants p < %.2f (Holm >= %d), group p %.3g; widening %d/%d " + ...
                "(Holm >= %d), group p %.3g\n", seed, fam, out.n_sig_loc, n, opts.alpha, out.n_holm_loc, ...
                out.p_group_loc, out.n_sig_scale, n, out.n_holm_scale, out.p_group_scale);
        end
    end
    summary = vertcat(rows{:});
    summary.p_group_loc_holm = holm_adjust(summary.p_group_loc);
    summary.p_group_scale_holm = holm_adjust(summary.p_group_scale);
    participants = vertcat(parts{:});

    out_root = opts.out_root;
    if strlength(out_root) == 0
        out_root = fullfile(folder, "wscv", "mapwide_shift");
    end
    if ~isfolder(out_root)
        mkdir(out_root);
    end
    nb_sub = numel(subjects_ref);
    writetable(summary, fullfile(out_root, sprintf("mapwide_shift_summary_rad%d_n%d.csv", radius, nb_sub)));
    writetable(participants, fullfile(out_root, sprintf("mapwide_shift_participants_rad%d_n%d.csv", radius, nb_sub)));
    fprintf("%d maps -> %s\n", height(summary), out_root);
end

function n = holm_count(p, alpha)
% number of rejections of Holm's step-down procedure
    p = sort(p(~isnan(p)));
    m = numel(p);
    n = find(p(:) > alpha ./ (m - (1:m)' + 1), 1) - 1;
    if isempty(n)
        n = m;
    end
end

function q = holm_adjust(p)
    p = p(:);
    m = numel(p);
    [ps, order] = sort(p);
    adj = min(1, cummax((m - (1:m)' + 1) .* ps));
    q = nan(m, 1);
    q(order) = adj;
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

function label = seed_label(folder, ch)
% <seed>_<L|R> from the folder name, channel "right" is the left seed
    [~, base, ext] = fileparts(folder);
    base = string(base) + string(ext);
    name = extractBetween(base, "__", "_WSCV_");
    if isempty(name)
        name = base;
    end
    hemi = "R";
    if ch == "right"
        hemi = "L";
    end
    label = name(1) + "_" + hemi;
end
