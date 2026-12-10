function criteria = vx_exclusion_criteria(specs, qc_folder, grid_size, opts)
% exclusion masks from mask_remove_vxoutliers flags, one struct per spec
% spec: <tag> (own mask), <tag>@<k> (flagged by >= k subjects), <tag>@stat
% tag is a folder of qc_folder, e.g. fdr0.05 or range20
arguments
    specs (1,:) string
    qc_folder (1,1) string
    grid_size (1,3) double
    opts.group_q (1,1) double {mustBePositive} = 0.05
    opts.allow_participant (1,1) logical = true
    opts.create_missing (1,1) logical = true
end
    if isempty(specs)
        specs = default_specs(opts.allow_participant);
    end
    loaded = containers.Map();
    criteria = struct('spec', {}, 'label', {}, 'tag', {}, 'kind', {}, 'k', {}, 'k_rule', {}, 'group_q', {}, ...
        'excluded', {}, 'flags', {}, 'subjects', {}, 'mask_indices', {}, 'folder', {});
    for spec = specs
        parts = split(spec, "@");
        tag = parts(1);
        if ~isKey(loaded, char(tag))
            loaded(char(tag)) = load_flags(tag, qc_folder, grid_size, opts.create_missing);
        end
        F = loaded(char(tag));
        c = struct('spec', spec, 'label', "", 'tag', tag, 'kind', "group", 'k', NaN, 'k_rule', "", ...
            'group_q', opts.group_q, 'excluded', zeros(0, 1), 'flags', [], 'subjects', F.subjects, ...
            'mask_indices', F.mask_indices, 'folder', "");
        if numel(parts) == 1
            if ~opts.allow_participant
                error("criterion ""%s"": a per-participant mask cannot be applied at the group level (use <tag>@<k> or <tag>@stat).", spec);
            end
            c.kind = "participant";
            c.flags = F.flags;
            c.k_rule = "each participant's own mask";
            c.label = tag + " per participant";
            c.folder = tag + "_participant";
        elseif numel(parts) == 2 && parts(2) == "stat"
            c.k = chance_agreement_k(F.flags, opts.group_q);
            c.k_rule = sprintf("statistical (chance agreement, FDR %g)", opts.group_q);
            if isnan(c.k)
                c.label = tag + " (none beyond chance)";
                c.folder = tag + "_none";
            else
                c.excluded = F.mask_indices(sum(F.flags, 2) >= c.k);
                c.label = tag + sprintf(" k>=%d (FDR %g)", c.k, opts.group_q);
                c.folder = tag + sprintf("_k%d", c.k);
            end
        else
            c.k = str2double(parts(end));
            if numel(parts) ~= 2 || isnan(c.k) || c.k < 1 || c.k ~= round(c.k)
                error("criterion ""%s"": expected <tag>, <tag>@<k> (k >= 1) or <tag>@stat.", spec);
            end
            c.k_rule = "fixed";
            c.excluded = F.mask_indices(sum(F.flags, 2) >= c.k);
            c.label = tag + sprintf(" k>=%d", c.k);
            c.folder = tag + sprintf("_k%d", c.k);
        end
        criteria(end + 1) = c;
    end
end

function specs = default_specs(allow_participant)
% fdr0.05@stat is the primary mask, the others are sensitivity checks
    specs = ["fdr0.05@stat", "fdr0.01@stat", "fdr0.1@stat", "sd2.5@stat", "robust_z3@stat", ...
        "range20@stat", "range20@1", "range20@2"];
    if allow_participant
        specs = ["fdr0.05", "range20", specs];
    end
end

function F = load_flags(tag, qc_folder, grid_size, create_missing)
% a missing criterion is made with mask_remove_vxoutliers
    file = fullfile(qc_folder, tag, "outlier_flags.mat");
    if ~isfile(file) && create_missing
        tok = regexp(tag, '^(fdr|range|sd|robust_z)(.+)$', 'tokens', 'once');
        threshold = NaN;
        if ~isempty(tok)
            threshold = str2double(tok{2});
        end
        if isnan(threshold) || tag ~= string(tok{1}) + sprintf("%g", threshold)
            error("%s does not exist, and ""%s"" is not a canonical criterion tag " + ...
                "(<fdr|range|sd|robust_z><threshold>, e.g. fdr0.1, range20) to create it from.", file, tag);
        end
        fprintf("creating %s with mask_remove_vxoutliers\n", fullfile(qc_folder, tag));
        mask_remove_vxoutliers('criterion', string(tok{1}), 'threshold', threshold, 'qc_folder', qc_folder);
    end
    if ~isfile(file)
        error("%s does not exist (run mask_remove_vxoutliers).", file);
    end
    F = load(file, 'flags', 'subjects', 'mask_indices', 'grid_size');
    if ~isequal(F.grid_size(:)', grid_size(:)')
        error("%s is on a %s grid, not %s.", tag, mat2str(F.grid_size), mat2str(grid_size));
    end
end
