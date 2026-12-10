function template = create_template(volumeShape, radius, padding)
    X = volumeShape(1); Y = volumeShape(2); Z = volumeShape(3);
    template.volShape = volumeShape;
    template.X = X; template.Y = Y; template.Z = Z;
    template.radius = radius;
    template.padding = padding;

    % offsets of the voxels within the radius
    [dx, dy, dz] = ndgrid(-radius:radius, -radius:radius, -radius:radius);
    keepR = (dx.^2 + dy.^2 + dz.^2) <= radius^2;
    template.dx_r = int16(dx(keepR));
    template.dy_r = int16(dy(keepR));
    template.dz_r = int16(dz(keepR));
    template.maxnbvx = numel(template.dx_r);

    % offsets of the voxels closer than the padding
    if padding > 0
        rp = padding - 1;
        [dxp, dyp, dzp] = ndgrid(-rp:rp, -rp:rp, -rp:rp);
        keepP = (dxp.^2 + dyp.^2 + dzp.^2) < padding^2;
        template.dx_p = int16(dxp(keepP));
        template.dy_p = int16(dyp(keepP));
        template.dz_p = int16(dzp(keepP));
    else
        template.dx_p = int16([]); template.dy_p = int16([]); template.dz_p = int16([]);
    end
end
