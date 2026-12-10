function roiCoords = getroicoord(centerIndex, template)
    X = template.X; Y = template.Y; Z = template.Z;

    idx0 = centerIndex - 1;
    cx = mod(idx0, X) + 1;
    cy = mod(floor(idx0 / X), Y) + 1;
    cz = floor(idx0 / (X*Y)) + 1;

    x = cx + double(template.dx_r);
    y = cy + double(template.dy_r);
    z = cz + double(template.dz_r);

    ok = (x >= 1 & x <= X & y >= 1 & y <= Y & z >= 1 & z <= Z);

    roiCoords = [x(ok)'; y(ok)'; z(ok)'];
end
