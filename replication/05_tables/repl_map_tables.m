function [summary, clusters, fisher_error] = repl_map_tables(cfg, folder, variant, test_root, atlas)
% map summary and cluster tables of the significant centres of the npc or npcstd maps of the seed's channel
% folder: results folder (participant-level statistics), test_root: folder holding the temporal_null_firstlevel_<variant>_*
% results to tabulate (the unmasked ones, or those of a voxel exclusion mask)
    auditory = ["Early auditory", "Auditory assoc."];
    log_tiny = log(realmin);
    group_dir = fullfile(folder, "wscv", "group");
    unmasked_root = group_dir;
    if variant == "npcstd"
        unmasked_root = fullfile(folder, "wscv", "group_npcstd");
    end
    ch = cfg.channel;
    rows = cell(0, 1);
    cluster_rows = cell(0, 1);
    fisher_error = 0;

    for fam = cfg.families
        % participants' z at every centre; the Fisher terms of the participants sum to the statistic of the test
        stats = load(fullfile(group_dir, sprintf("temporal_null_firstlevel_stats_%s_rad%d_ch_%s.mat", fam, cfg.radius, ch)), ...
            'z_parametric', 'center_indices', 'corr_full', 'corr_res_real');
        all_centres = double(stats.center_indices(:));
        z = double(stats.z_parametric);
        drop_all = 1 - mean(double(stats.corr_res_real), 1) ./ mean(double(stats.corr_full), 1);  % group drop of every centre
        if variant == "npcstd"
            std_file = fullfile(unmasked_root, sprintf("temporal_null_firstlevel_npcstd_%s_rad%d_ch_%s", fam, cfg.radius, ch), "npc_stats.mat");
            s = load(std_file, 'std_loc_obs', 'std_scale_obs');
            z = (z - s.std_loc_obs(:)) ./ s.std_scale_obs(:);
        end
        log_p = log(0.5 * erfc(z / sqrt(2)));
        log_p(log_p < log_tiny) = log_tiny;
        terms = -2 * log_p;

        test_file = fullfile(test_root, sprintf("temporal_null_firstlevel_%s_%s_rad%d_ch_%s", variant, fam, cfg.radius, ch), "npc_stats.mat");
        if ~isfile(test_file)
            fprintf("%s: no %s result for %s, skipped\n", test_root, variant, fam);
            continue
        end
        s = load(test_file, 'X_obs', 'maxstat', 'fivecent', 'center_indices');
        centres = double(s.center_indices(:));
        [found, at] = ismember(centres, all_centres);
        if ~all(found)
            error("%s: %d centres are not in the participant-level statistics.", test_file, nnz(~found));
        end
        X = double(s.X_obs(:));
        terms_here = terms(:, at);
        fisher_error = max(fisher_error, max(abs(sum(terms_here, 1)' - X) ./ max(abs(X), 1)));

        significant = logical(s.fivecent(:));
        threshold = prctile(double(s.maxstat(:)), 95);
        idx = centres(significant);
        n = numel(idx);
        ratio = X(significant) / threshold;
        drop = drop_all(at(significant))';
        positive = mean(z(:, at(significant)) > 0, 1)';
        top = zeros(n, 1);
        if n > 0
            top = max(terms_here(:, significant), [], 1)';
        end
        share = top ./ X(significant);
        kept = (X(significant) - top) > threshold;

        if n > 0
            groups = region_group(atlas, idx);
            values = [100 * mean(ismember(groups, auditory)), 100 * median(drop), 100 * max(drop), 100 * median(positive), ...
                100 * median(share), 100 * mean(kept), threshold, max(ratio)];
        else
            values = [nan(1, 6), threshold, nan];
        end
        rows{end + 1, 1} = table(fam, n, values(1), values(2), values(3), values(4), values(5), values(6), values(7), values(8), ...
            'VariableNames', ["family", "n_centres", "pct_auditory", "drop_median_pct", "drop_max_pct", ...
            "participants_positive_median_pct", "largest_share_median_pct", "kept_pct", "fwe05_threshold", "peak_over_threshold"]);
        if n > 0
            cluster_rows{end + 1, 1} = cluster_table(fam, idx, ratio, drop, atlas); %#ok<AGROW>
        end
    end
    summary = vertcat(rows{:});
    clusters = vertcat(cluster_rows{:});
end

function T = cluster_table(fam, idx, ratio, drop, atlas)
% 18-connected clusters of at least 10 centres, largest first
    min_extent = 10;
    volume = false(atlas.grid_size);
    volume(idx) = true;
    cc = bwconncomp(volume, 18);
    % numbered by the first voxel in row-major order (as scipy does), so that clusters of equal extent keep the order of the published tables
    first = zeros(1, cc.NumObjects);
    for c = 1:cc.NumObjects
        [a, b, d] = ind2sub(atlas.grid_size, cc.PixelIdxList{c});
        first(c) = min(((a - 1) * atlas.grid_size(2) + (b - 1)) * atlas.grid_size(3) + d);
    end
    [~, by_first] = sort(first);
    label = zeros(atlas.grid_size);
    for c = 1:cc.NumObjects
        label(cc.PixelIdxList{by_first(c)}) = c;
    end
    cluster_of = label(idx);
    [i, j, k] = ind2sub(atlas.grid_size, idx);
    ijk = [i, j, k] - 1;  % counted from 0 as the affine
    out = struct('extent', {}, 'ratio', {}, 'parcel', {}, 'drop_peak', {}, 'drop_p90', {}, 'bary', {}, 'bary_parcel', {});
    for c = 1:cc.NumObjects
        in = cluster_of == c;
        if nnz(in) < min_extent
            continue
        end
        r = ratio;
        r(~in) = -Inf;
        [peak_ratio, peak] = max(r);
        d = drop(in);
        w = max(d, 0);
        if ~any(d > 0)
            w = ones(size(d));
        end
        bary_ijk = sum(ijk(in, :) .* w, 1) / sum(w);
        bary = atlas.affine(1:3, 1:3) * bary_ijk' + atlas.affine(1:3, 4);
        bary_idx = sub2ind(atlas.grid_size, rint(bary_ijk(1)) + 1, rint(bary_ijk(2)) + 1, rint(bary_ijk(3)) + 1);
        out(end + 1) = struct('extent', nnz(in), 'ratio', peak_ratio, 'parcel', parcel_name(atlas, idx(peak)), ...
            'drop_peak', 100 * max(d), 'drop_p90', 100 * numpy_percentile(d, 90), 'bary', bary', ...
            'bary_parcel', parcel_name(atlas, bary_idx)); %#ok<AGROW>
    end
    if isempty(out)
        T = table();
        return
    end
    [~, order] = sort([out.extent], 'descend');
    out = out(order);
    n = numel(out);
    T = table(repmat(fam, n, 1), [out.extent]', [out.ratio]', string({out.parcel})', [out.drop_peak]', [out.drop_p90]', ...
        arrayfun(@(o) o.bary(1), out)', arrayfun(@(o) o.bary(2), out)', arrayfun(@(o) o.bary(3), out)', string({out.bary_parcel})', ...
        'VariableNames', ["family", "extent", "peak_over_threshold", "peak_parcel", "drop_peak_pct", "drop_p90_pct", ...
        "bary_x", "bary_y", "bary_z", "bary_parcel"]);
end

function group = region_group(atlas, idx)
% group of each voxel: its HCPex parcel; else cerebellum or brainstem; else the nearest parcel within 2 voxels; else ""
    group = strings(numel(idx), 1);
    for q = 1:numel(idx)
        id = atlas.hcpex(idx(q));
        if id > 0
            group(q) = group_of_parcel(atlas, id);
        elseif ismember(atlas.nmm(idx(q)), atlas.cerebellum)
            group(q) = "Cerebellum";
        elseif atlas.nmm(idx(q)) == atlas.brainstem
            group(q) = "Brainstem";
        elseif atlas.dist(idx(q)) <= 2
            group(q) = group_of_parcel(atlas, atlas.hcpex(atlas.near(idx(q))));
        end
    end
end

function group = group_of_parcel(atlas, id)
    name = atlas.names(id);
    parcel = name(3:end);
    group = "";
    if id <= 360
        if isKey(atlas.section_of, parcel)
            group = string(atlas.section_of(parcel));
        end
    elseif isKey(atlas.subcortical_of, parcel)
        group = string(atlas.subcortical_of(parcel));
    else
        group = "Subcortical other";
    end
end

function name = parcel_name(atlas, idx)
% HCPex parcel of a voxel; else Cerebellum or Brainstem; else the nearest parcel within 2 voxels; else White matter
    if atlas.hcpex(idx) > 0
        name = string(atlas.names(atlas.hcpex(idx)));
    elseif ismember(atlas.nmm(idx), atlas.cerebellum)
        name = "Cerebellum";
    elseif atlas.nmm(idx) == atlas.brainstem
        name = "Brainstem";
    elseif atlas.dist(idx) <= 2
        name = string(atlas.names(atlas.hcpex(atlas.near(idx))));
    else
        name = "White matter";
    end
end

function x = rint(x)
    r = round(x);
    tie = abs(x - fix(x)) == 0.5;
    r(tie) = 2 * round(x(tie) / 2);
    x = r;
end

function p = numpy_percentile(x, q)
% percentile with linear interpolation between the order statistics
    x = sort(x(:));
    pos = (numel(x) - 1) * q / 100 + 1;
    lo = floor(pos);
    hi = min(lo + 1, numel(x));
    p = x(lo) + (pos - lo) * (x(hi) - x(lo));
end
