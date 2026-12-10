function [center_indices, source_stats, target_stats] = extract_canvars(ctx, center_positions)
% first canonical variate of the seed and of each target sphere
% ctx from load_canon_fit, center_positions picks a chunk of centers
arguments
    ctx (1,1) struct
    center_positions double = []
end

    if isempty(center_positions)
        positions = (1:ctx.nb_centers_total)';
    else
        positions = center_positions(:);
    end
    nb_out = numel(positions);

    source_stats = zeros(ctx.T, nb_out, 'single');
    target_stats = zeros(ctx.T, nb_out, 'single');

    cr = "";
    co = onCleanup(@() fprintf('\n'));
    init_time = tic;
    last_toc = toc(init_time);
    for j = 1:nb_out
        i = positions(j);
        if toc(init_time) > last_toc + 1
            msg = compose("%d out of %d", j, nb_out);
            fprintf(cr + msg);
            cr = repmat('\b', 1, strlength(msg));
            last_toc = toc(init_time);
        end
        current_indx = ctx.center_indices(i);
        [~, keepIndices] = extract_roi_from_template(nan, current_indx, ctx.targetRoiTemplate);
        targetRoi = ctx.getTS(keepIndices);
        [s_i, t_i] = ctx.analyserapply(ctx.source_pca_score, targetRoi, ctx.coeff{i});
        source_stats(:, j) = s_i(:, 1);
        target_stats(:, j) = t_i(:, 1);
    end

    center_indices = ctx.center_indices(positions);
end
