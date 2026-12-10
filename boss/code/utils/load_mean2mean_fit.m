function ctx = load_mean2mean_fit(model, nifti_image, channel, radius)
% like load_canon_fit, but no weights: the fit only selected the centers
% seed_mean is one series shared by all the centers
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
    getTS = @(idx) data2D(idx, :).';

    load(model.center_indices{template_index, ch_indx}, 'center_indices');

    ctx = struct();
    ctx.channel = channel;
    ctx.radius = radius;
    ctx.T = T;
    ctx.getTS = getTS;
    ctx.center_indices = center_indices(:);
    ctx.nb_centers_total = numel(ctx.center_indices);
    ctx.seed_mean = mean(getTS(find(model.sourceRegionMask{region_index})), 2);
    ctx.targetRoiTemplate = model.targetRoiTemplate{template_index};
end
