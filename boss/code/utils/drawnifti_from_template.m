function outnifti = drawnifti_from_template(outnifti, indices, template, values, brick)
    if ~(isa(outnifti, 'double') && isa(values, 'double'))
        % not double, sums would round differently when vectorized
        outnifti = paint_per_center(outnifti, indices, template, values, brick);
        return
    end
    n = length(values);
    values = values(:);
    values = values(1:n);
    indices = indices(:);
    indices = indices(1:n);
    keep = ~isnan(indices) & values ~= 0;

    % same as getroicoord, for all the centers at once
    X = template.X; Y = template.Y; Z = template.Z;
    idx0 = indices(keep)' - 1;
    cx = mod(idx0, X) + 1;
    cy = mod(floor(idx0 / X), Y) + 1;
    cz = floor(idx0 / (X*Y)) + 1;
    x = cx + double(template.dx_r(:));
    y = cy + double(template.dy_r(:));
    z = cz + double(template.dz_r(:));
    ok = (x >= 1 & x <= X & y >= 1 & y <= Y & z >= 1 & z <= Z);

    vol = size(outnifti, 1:3);
    lin = sub2ind(vol, x(ok), y(ok), z(ok));
    if isempty(lin)
        return
    end
    vals = repmat(values(keep)', size(x, 1), 1);
    vals = vals(ok);

    brick_vals = outnifti(:, :, :, brick);
    painted = unique(lin);
    % the current value goes first, then the centers in order
    sums = accumarray([painted; lin], [brick_vals(painted); vals], [prod(vol), 1]);
    counts = accumarray(lin, 1, [prod(vol), 1]);
    brick_vals(painted) = sums(painted) ./ counts(painted);
    outnifti(:, :, :, brick) = brick_vals;
end

function outnifti = paint_per_center(outnifti, indices, template, values, brick)
    values_counter = zeros(size(outnifti));
    for i = 1:length(values)
        if isnan(indices(i)) || values(i) == 0
            continue
        end
        roiCoords = getroicoord(indices(i), template);
        for j = 1: size(roiCoords, 2)
            x = roiCoords(1, j); y = roiCoords(2, j); z = roiCoords(3, j);

            outnifti(x, y, z, brick) = outnifti(x, y, z, brick) + values(i);
            values_counter(x, y, z, brick) = values_counter(x, y, z, brick) + 1;
        end
    end
    nonzeroes_counter = values_counter > 0;
    outnifti(nonzeroes_counter) = outnifti(nonzeroes_counter) ./ values_counter(nonzeroes_counter);
end
