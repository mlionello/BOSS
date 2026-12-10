function out = compare_carriers(data_dir, opts)
% do the same participants carry the npc maps of different seeds?
% from the tables of participant_influence in data_dir
arguments
    data_dir (1,1) string = "../npc/participant_influence"
    opts.out_dir (1,1) string = ""
    opts.min_centres (1,1) double = 100
    opts.rated (1,:) string = ["emo_rated", "emo_rated_res"]
    opts.n_perm (1,1) double {mustBeInteger, mustBePositive} = 10000
    opts.rng_seed (1,1) double = 0
end
    if strlength(opts.out_dir) == 0
        opts.out_dir = data_dir;
    end
    M = readtable(fullfile(data_dir, "participant_influence_maps.csv"), 'TextType', 'string');
    P = readtable(fullfile(data_dir, "participant_influence_participants.csv"), 'TextType', 'string');
    subjects = unique(P.subject);
    n = numel(subjects);

    % one row per map: seed region x model x hemisphere x family
    K = M(:, ["seed_region", "model", "hemi", "family", "seed", "n_npc"]);
    nm = height(K);
    share = nan(n, nm);
    lock = nan(n, nm);
    shift = nan(n, nm);
    spread = nan(n, nm);
    for k = 1:nm
        r = P(P.seed == K.seed(k) & P.model == K.model(k) & P.family == K.family(k), :);
        [ok, pos] = ismember(subjects, r.subject);
        if ~all(ok) || height(r) ~= n
            error("%s %s %s: %d of %d participants.", K.seed(k), K.model(k), K.family(k), ...
                nnz(ok), n);
        end
        r = r(pos, :);
        share(:, k) = r.share_npc;
        lock(:, k) = r.z_lock;
        shift(:, k) = r.z_map_loc;
        spread(:, k) = r.z_map_scale;
    end
    % maps with enough significant centers for the share
    big = K.n_npc >= opts.min_centres;
    group = repmat("acoustic_predicted", nm, 1);
    group(ismember(K.family, opts.rated)) = "rated";

    rows = cell(0, 1);
    idx = zeros(0, 2);
    % pairs of maps of the same family
    for a = 1:nm - 1
        for b = a + 1:nm
            if K.family(a) ~= K.family(b)
                continue
            end
            same_seed = K.seed_region(a) == K.seed_region(b);
            same_model = K.model(a) == K.model(b);
            same_hemi = K.hemi(a) == K.hemi(b);
            if same_seed && same_model && same_hemi
                continue
            end
            rho_share = NaN;
            if big(a) && big(b)
                rho_share = spearman(share(:, a), share(:, b));
            end
            rows{end + 1, 1} = table(group(a), pair_class(same_seed, same_model, same_hemi), K.family(a), ...
                K.seed_region(a) + " " + K.model(a) + " " + K.hemi(a), K.seed_region(b) + " " + K.model(b) + " " + K.hemi(b), ...
                rho_share, spearman(lock(:, a), lock(:, b)), spearman(shift(:, a), shift(:, b)), ...
                spearman(spread(:, a), spread(:, b)), 'VariableNames', ["group", "class", "family", "map_a", "map_b", ...
                "rho_share", "rho_lock", "rho_shift", "rho_spread"]);
            idx(end + 1, :) = [a, b];
        end
    end
    pairs = vertcat(rows{:});

    % per pair of seed regions and models
    seeds2 = sort([K.seed_region(idx(:, 1)), K.seed_region(idx(:, 2))], 2);
    models2 = [K.model(idx(:, 1)), K.model(idx(:, 2))];
    models = repmat("mixed", height(pairs), 1);
    same = models2(:, 1) == models2(:, 2);
    models(same) = models2(same, 1);
    key = seeds2(:, 1) + " - " + seeds2(:, 2);
    rows = cell(0, 1);
    for g = ["rated", "acoustic_predicted"]
        for k = unique(key)'
            for c = unique(models)'
                in = pairs.group == g & key == k & models == c;
                if ~any(in)
                    continue
                end
                first = find(in, 1);
                for m = ["share", "lock", "shift", "spread"]
                    x = pairs.("rho_" + m)(in);
                    x = x(isfinite(x));
                    q = [NaN NaN NaN];
                    if ~isempty(x)
                        q = [median(x), min(x), max(x)];
                    end
                    rows{end + 1, 1} = table(g, seeds2(first, 1), seeds2(first, 2), c, m, q(1), q(2), q(3), numel(x), ...
                        'VariableNames', ["group", "seed_a", "seed_b", "models", "measure", "median_rho", "min_rho", ...
                        "max_rho", "n_pairs"]);
                end
            end
        end
    end
    by_pair = vertcat(rows{:});
    classes = ["same seed, other hemisphere", "same seed, other model", "same seed, other model and hemisphere", ...
        "other seed, same model and hemisphere", "other seed, other model or hemisphere"];
    rows = cell(0, 1);
    for g = ["rated", "acoustic_predicted"]
        for c = classes
            in = pairs.group == g & pairs.class == c;
            for m = ["share", "lock", "shift", "spread"]
                x = pairs.("rho_" + m)(in);
                x = x(isfinite(x));
                q = [NaN NaN NaN];
                if ~isempty(x)
                    q = [median(x), prctile(x, 25), prctile(x, 75)];
                end
                rows{end + 1, 1} = table(g, c, m, q(1), q(2), q(3), numel(x), 'VariableNames', ...
                    ["group", "class", "measure", "median_rho", "p25", "p75", "n_pairs"]);
            end
        end
    end
    summary = vertcat(rows{:});

    % carrier score: mean rank of the share over a seed's maps (1 = largest)
    ranks = nan(n, nm);
    for k = find(big)'
        ranks(:, k) = tiedrank(-share(:, k));
    end
    rows = cell(0, 1);
    units = cell(0, 1);
    for g = ["rated", "acoustic_predicted"]
        for s = unique(K.seed_region)'
            for h = ["both", "L", "R"]
                in = big & group == g & K.seed_region == s;
                if h ~= "both"
                    in = in & K.hemi == h;
                end
                if ~any(in)
                    continue
                end
                score = mean(ranks(:, in), 2);
                units{end + 1, 1} = struct('group', g, 'seed_region', s, 'hemi', h, 'score', score);
                rows{end + 1, 1} = table(repmat(g, n, 1), repmat(s, n, 1), repmat(h, n, 1), subjects, score, ...
                    sum(ranks(:, in) <= 3, 2), repmat(nnz(in), n, 1), 'VariableNames', ["group", "seed_region", "hemi", ...
                    "subject", "mean_rank", "n_top3", "n_maps"]);
            end
        end
    end
    carriers = vertcat(rows{:});
    U = [units{:}];

    % permutations of the participants' labels
    rs = RandStream('mt19937ar', 'Seed', opts.rng_seed);
    perm = zeros(n, opts.n_perm);
    for i = 1:opts.n_perm
        perm(:, i) = randperm(rs, n)';
    end
    rows = cell(0, 1);
    for g = ["rated", "acoustic_predicted"]
        both = U([U.group] == g & [U.hemi] == "both");
        for i = 1:numel(both) - 1
            for j = i + 1:numel(both)
                rows{end + 1, 1} = overlap_row(g, "other seed", both(i), both(j), subjects, perm);
            end
        end
        for s = unique([U([U.group] == g).seed_region])
            L = U([U.group] == g & [U.seed_region] == s & [U.hemi] == "L");
            R = U([U.group] == g & [U.seed_region] == s & [U.hemi] == "R");
            if ~isempty(L) && ~isempty(R)
                rows{end + 1, 1} = overlap_row(g, "same seed, other hemisphere", L, R, subjects, perm);
            end
        end
    end
    overlap = vertcat(rows{:});

    if ~isfolder(opts.out_dir)
        mkdir(opts.out_dir);
    end
    writetable(pairs, fullfile(opts.out_dir, "participant_influence_cross_seed_pairs.csv"));
    writetable(summary, fullfile(opts.out_dir, "participant_influence_cross_seed.csv"));
    writetable(by_pair, fullfile(opts.out_dir, "participant_influence_cross_seed_by_pair.csv"));
    writetable(carriers, fullfile(opts.out_dir, "participant_influence_carriers.csv"));
    writetable(overlap, fullfile(opts.out_dir, "participant_influence_carrier_overlap.csv"));
    out = struct('pairs', pairs, 'summary', summary, 'by_pair', by_pair, 'carriers', carriers, 'overlap', overlap);
    fprintf("%d maps, %d pairs of maps, %d seed regions -> %s\n", nm, height(pairs), ...
        numel(unique(K.seed_region)), opts.out_dir);
end

function c = pair_class(same_seed, same_model, same_hemi)
    if same_seed && same_model
        c = "same seed, other hemisphere";
    elseif same_seed && same_hemi
        c = "same seed, other model";
    elseif same_seed
        c = "same seed, other model and hemisphere";
    elseif same_model && same_hemi
        c = "other seed, same model and hemisphere";
    else
        c = "other seed, other model or hemisphere";
    end
end

function row = overlap_row(g, class, A, B, subjects, perm)
% correlation of two carrier scores, two-sided permutation p
    ra = tiedrank(A.score);
    rb = tiedrank(B.score);
    rho = corr(ra, rb);
    rp = ra(perm);
    rp = (rp - mean(rp, 1)) ./ vecnorm(rp - mean(rp, 1));
    rbc = (rb - mean(rb)) / norm(rb - mean(rb));
    null = rbc' * rp;
    p = (1 + nnz(abs(null) >= abs(rho) - 1e-12)) / (numel(null) + 1);
    [~, ia] = sort(A.score);
    [~, ib] = sort(B.score);
    ta = subjects(ia(1:3));
    tb = subjects(ib(1:3));
    label = @(U) U.seed_region + ternary(U.hemi == "both", "", " " + U.hemi);
    row = table(g, class, label(A), label(B), rho, p, strjoin(ta, " "), strjoin(tb, " "), ...
        strjoin(intersect(ta, tb, 'stable'), " "), 'VariableNames', ["group", "class", "a", "b", "rho", "p_perm", ...
        "top3_a", "top3_b", "top3_shared"]);
end

function r = spearman(x, y)
    r = NaN;
    ok = isfinite(x) & isfinite(y);
    if nnz(ok) > 2 && std(x(ok)) > 0 && std(y(ok)) > 0
        r = corr(x(ok), y(ok), 'Type', 'Spearman');
    end
end

function v = ternary(c, a, b)
    if c
        v = a;
    else
        v = b;
    end
end
