function [group_root, passing_centers_real, X_obs] = write_npc_group( ...
        X_obs, X_null, draws, output_folder, feat, radius, ch, suffix, common_centers, model, info_nifti, ...
        z_parametric_all, pval_parametric_all, corr_full_all, corr_res_all, sublist, opts)
        % group result of npc: X_obs [1 x centers] Fisher statistic over subjects,
        % X_null [draws x centers] the same for the null draws (or opts.maxstat)
        % writes passing_centers, npc_stats, maps and a csv into group_root
arguments
    X_obs (1,:) double
    X_null (:,:) {mustBeNumeric}
    draws (1,:) double
    output_folder (1,1) string
    feat (1,1) string
    radius (1,1) double
    ch (1,1) string
    suffix (1,1) string
    common_centers (:,1) double
    model
    info_nifti
    z_parametric_all (:,:) double
    pval_parametric_all (:,:) double
    corr_full_all (:,:) double
    corr_res_all (:,:) double
    sublist (1,:) string
    opts.tag (1,1) string = ""
    opts.u_rule (1,1) string = ""
    opts.group_root (1,1) string = ""
    opts.maxstat double = []
    opts.variant (1,1) string {mustBeMember(opts.variant, ["npc", "npcstd"])} = "npc"
    opts.extra (1,1) struct = struct()
end

    variant_name = opts.variant;
    % default folder, the standardized variant passes its own
    group_root = opts.group_root;
    if strlength(group_root) == 0
        group_root = fullfile(output_folder, "wscv", "group", ...
            sprintf("temporal_null_firstlevel%s_%s_%s_rad%d_ch_%s", opts.tag, variant_name, feat, radius, ch));
    end
    if ~exist(group_root, 'dir')
        mkdir(group_root);
    end

    if isempty(opts.maxstat)
        result = npc_fisher_maxstat(X_obs, X_null);
    else
        result = npc_fwe_from_maxstat(X_obs, opts.maxstat(:));
    end
    fprintf("%s/%s -- %d synchronized draws, max-stat 95th percentile %.2f, %d/%d centers pass FWE .05\n", ...
        feat, ch, numel(result.maxstat), prctile(result.maxstat, 95), nnz(result.fivecent), numel(X_obs));

    passing_centers = struct();
    passing_centers.fivecent = {common_centers(result.fivecent)};
    passing_centers.cent = {common_centers(result.cent)};
    passing_centers.mill = {common_centers(result.mill)};
    save(fullfile(group_root, "passing_centers.mat"), 'passing_centers');
    result.draws = draws;
    result.center_indices = common_centers;
    result.u_rule = opts.u_rule;
    % opts.extra goes into npc_stats too
    for name = string(fieldnames(opts.extra))'
        assert(~isfield(result, name), "opts.extra must not overwrite the result's own field '%s'.", name);
        result.(name) = opts.extra.(name);
    end
    save(fullfile(group_root, sprintf("npc_stats%s.mat", suffix)), '-struct', 'result');

    passing_centers_real = passing_centers.fivecent{1};

    rad_idx_template = find(model.targetRadius == radius, 1);
    template = model.targetRoiTemplate{rad_idx_template};
    map_base = sprintf("Result_temporal_null_X2map_%s_%s_rad%d_ch_%s", variant_name, feat, radius, ch);
    % maps of the statistic and 1 - pval_fwe, then the statistic where it passes
    write_center_map(common_centers, X_obs(:), map_base);
    write_center_map(common_centers, 1 - result.pval_fwe(:), ...
        sprintf("Result_temporal_null_pfwe_rec_%s_%s_rad%d_ch_%s", variant_name, feat, radius, ch));
    for level = [struct('field', "fivecent", 'tag', "fwe05"), struct('field', "cent", 'tag', "fwe01"), ...
            struct('field', "mill", 'tag', "fwe001")]
        pass = result.(level.field);
        if any(pass)
            write_center_map(common_centers(pass), X_obs(pass)', map_base + "_" + level.tag);
        else
            delete_map(map_base + "_" + level.tag);
            fprintf("%s/%s -- no center passes %s, %s map not written.\n", ...
                feat, ch, level.tag, level.tag);
        end
    end

    % inputs of each subject to the combination
    Tsum = table();
    Tsum.subject = sublist(:);
    Tsum.mean_z_parametric = mean(z_parametric_all, 2, 'omitnan');
    Tsum.mean_pval_parametric = mean(pval_parametric_all, 2, 'omitnan');
    Tsum.mean_corr_full = mean(corr_full_all, 2, 'omitnan');
    Tsum.mean_corr_res_real = mean(corr_res_all, 2, 'omitnan');
    csv_file = fullfile(group_root, sprintf("temporal_null_firstlevel_%s_%s_rad%d_ch_%s_summary.csv", variant_name, feat, radius, ch));
    writetable(Tsum, csv_file);

    function delete_map(base)
    % niftiwrite of older releases wrote .nii.nii.gz
        for old = base + [".nii.gz", ".nii.nii.gz"]
            if isfile(fullfile(group_root, old))
                delete(fullfile(group_root, old));
            end
        end
    end

    function write_center_map(centers, values, base)
    % base has no extension; 3D maps need ImageSize and PixelDimensions cut to 3
        outnifti = zeros([info_nifti.ImageSize(1:3), 1]);
        outnifti = drawnifti_from_template(outnifti, centers, template, values, 1);
        info_nifti_out = info_nifti;
        info_nifti_out.ImageSize = size(outnifti);
        info_nifti_out.PixelDimensions = info_nifti_out.PixelDimensions(1:numel(info_nifti_out.ImageSize));
        nb_nonfinite = nnz(~isfinite(outnifti));
        if nb_nonfinite > 0
            warning("%s: %d non-finite voxel(s) -- replaced with 0 before writing.", base, nb_nonfinite);
            outnifti(~isfinite(outnifti)) = 0;
        end
        delete_map(base);
        niftiwrite(single(outnifti), fullfile(group_root, base), info_nifti_out, 'Compressed', true);
    end
end
