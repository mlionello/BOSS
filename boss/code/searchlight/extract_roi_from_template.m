function [roiOut, keepIndices] = extract_roi_from_template(sourceRegion2D, centerIndex, template)
if ~isfield(template, 'X')
    % extract the correct indices in the roi from the template
    roiIndices = centerIndex + template.indices;

    % for each index in the roi, get the coordinates and check they are
    % one radius away from the given center
    [centerCoord(1), centerCoord(2), centerCoord(3)] = ind2sub(template.size, centerIndex);

    [roiCoord(1, :), roiCoord(2, :), roiCoord(3, :)] = ind2sub(template.size, roiIndices);
    rm_coord = sqrt(sum((roiCoord-centerCoord').^2, 1)) > template.radius;

    % remove the voxels not within the roi
    roiCoord(:, rm_coord) = [];

    % get back the indices from the coordinates
    keepIndices = sub2ind(template.size, roiCoord(1,:), roiCoord(2,:), roiCoord(3,:));
    % keepIndices_new = arrayfun(@(x) find(x==template.mask_indices), keepIndices)

    if numel(sourceRegion2D)==1 && isnan(sourceRegion2D)
        roiOut= nan;
    else
        roiOut = sourceRegion2D(keepIndices, :);
    
        % Remove the indices for those voxels outside the mask region
        roiOut(abs(roiOut(:,1))<1e-6, :) = [];
        roiOut = roiOut';
    end
else
    X = template.X; Y = template.Y; Z = template.Z;

    % linear index to x,y,z (ind2sub is slow here)
    idx0 = centerIndex - 1;
    cx = mod(idx0, X) + 1;
    cy = mod(floor(idx0 / X), Y) + 1;
    cz = floor(idx0 / (X*Y)) + 1;

    x = cx + double(template.dx_r);
    y = cy + double(template.dy_r);
    z = cz + double(template.dz_r);

    % remove the voxels outside the volume
    ok = (x >= 1 & x <= X & y >= 1 & y <= Y & z >= 1 & z <= Z);
    x = x(ok); y = y(ok); z = z(ok);

    keepIndices = x + (y-1)*X + (z-1)*X*Y;
    if numel(sourceRegion2D)==1 && isnan(sourceRegion2D)
        roiOut = nan;
    else
        roiOut = sourceRegion2D(keepIndices, :);
        % remove the voxels outside the mask region
        roiOut(abs(roiOut(:,1)) < 1e-6, :) = [];
        roiOut = roiOut.';
    end
end