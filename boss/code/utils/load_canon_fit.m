function ctx = load_canon_fit(model, nifti_image, channel, radius)
% what extract_canvars needs that does not change across chunks and features
arguments
    model
    nifti_image
    channel (1,1) string {mustBeMember(channel, ["left", "right"])}
    radius (1,1) double
end

    switch channel
        case "right"
            region_index = 1;  % source on the left hemisphere
            ch_indx = 2;  % right channel
        case "left"
            region_index = 2;  % source on the right hemisphere
            ch_indx = 1;  % left channel
    end

    template_index = find(model.targetRadius == radius, 1);
    if isempty(template_index)
        error("radius %g not among this model's targetRadius = [%s]", ...
            radius, strjoin(string(model.targetRadius), ", "));
    end

    nifti_image = single(nifti_image);
    T = size(nifti_image, 4);
    data2D = reshape(nifti_image, [], T);
    getTS = @(idx) data2D(idx, :).';  % [time x voxels]

    sourceIdx = find(model.sourceRegionMask{region_index});
    sourceRoi = getTS(sourceIdx);

    load(model.coeff{template_index, ch_indx}, 'coeff');
    load(model.center_indices{template_index, ch_indx}, 'center_indices');
    load(model.pca_source{template_index, ch_indx}, 'pca_on_source', 'pca_source_mu_ch', 'pca_source_sigma_ch');

    source_pca_score = ((sourceRoi - pca_source_mu_ch{template_index, ch_indx}) ./ pca_source_sigma_ch{template_index, ch_indx}) * pca_on_source{template_index, ch_indx};

    ctx = struct();
    ctx.channel = channel;
    ctx.radius = radius;
    ctx.T = T;
    ctx.getTS = getTS;
    ctx.coeff = coeff;
    ctx.center_indices = center_indices(:);
    ctx.nb_centers_total = numel(ctx.center_indices);
    ctx.source_pca_score = source_pca_score;
    ctx.analyserapply = model.analyserapply;
    ctx.targetRoiTemplate = model.targetRoiTemplate{template_index};
end
