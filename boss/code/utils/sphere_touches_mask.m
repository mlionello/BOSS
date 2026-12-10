function touched = sphere_touches_mask(excluded, grid_size, template)
% true at the centers whose sphere contains an excluded voxel
arguments
    excluded (:,1) double
    grid_size (1,3) double
    template (1,1) struct
end
    if ~isfield(template, 'dx_r')
        error("template has no radius offsets (dx_r): not a create_template.m template.");
    end
    ex = false(grid_size);
    ex(excluded) = true;
    touched = false(grid_size);
    dx = double(template.dx_r);
    dy = double(template.dy_r);
    dz = double(template.dz_r);
    for o = 1:numel(dx)
        % touched(c) |= ex(c + d) for the centers c whose c + d is inside the grid
        xs = max(1, 1 - dx(o)):min(grid_size(1), grid_size(1) - dx(o));
        ys = max(1, 1 - dy(o)):min(grid_size(2), grid_size(2) - dy(o));
        zs = max(1, 1 - dz(o)):min(grid_size(3), grid_size(3) - dz(o));
        touched(xs, ys, zs) = touched(xs, ys, zs) | ex(xs + dx(o), ys + dy(o), zs + dz(o));
    end
end
