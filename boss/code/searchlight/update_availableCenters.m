function [availableCenters, nb_removed] = update_availableCenters(availableCenters, centerIndex, template)
    if isempty(template.dx_p)
        nb_removed = 0;
        return
    end

    X = template.X; Y = template.Y; Z = template.Z;

    idx0 = centerIndex - 1;
    cx = mod(idx0, X) + 1;
    cy = mod(floor(idx0 / X), Y) + 1;
    cz = floor(idx0 / (X*Y)) + 1;

    x = cx + double(template.dx_p);
    y = cy + double(template.dy_p);
    z = cz + double(template.dz_p);

    ok = (x >= 1 & x <= X & y >= 1 & y <= Y & z >= 1 & z <= Z);
    x = x(ok); y = y(ok); z = z(ok);

    rmIndices = x + (y-1)*X + (z-1)*X*Y;
    % searchlight keeps a running count of the available centers
    nb_removed = nnz(availableCenters(rmIndices));
    availableCenters(rmIndices) = 0;
end
