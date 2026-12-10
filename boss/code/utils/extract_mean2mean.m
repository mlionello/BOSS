function [center_indices, source_stats, target_stats, coupling_sign] = extract_mean2mean(ctx, center_positions)
% seed and sphere means, as extract_canvars does for the canonical variates
% each sphere takes the sign of its correlation with the seed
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

    target_stats = zeros(ctx.T, nb_out, 'single');

    cr = "";
    co = onCleanup(@() fprintf('\n'));
    init_time = tic;
    last_toc = toc(init_time);
    for j = 1:nb_out
        if toc(init_time) > last_toc + 1
            msg = compose("%d out of %d", j, nb_out);
            fprintf(cr + msg);
            cr = repmat('\b', 1, strlength(msg));
            last_toc = toc(init_time);
        end
        [~, keepIndices] = extract_roi_from_template(nan, ctx.center_indices(positions(j)), ctx.targetRoiTemplate);
        target_stats(:, j) = mean(ctx.getTS(keepIndices), 2);
    end

    source_stats = single(ctx.seed_mean);
    coupling_sign = sign(fast_corr(double(source_stats), double(target_stats)));
    coupling_sign(coupling_sign == 0) = 1;
    target_stats = target_stats .* single(coupling_sign);
    center_indices = ctx.center_indices(positions);
end
