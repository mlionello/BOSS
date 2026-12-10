function write_vx_map(values, mask_indices, grid_size, info_nifti, base)
% saves values [voxels x volumes] at mask_indices as a nifti (3D for one column)
% base has no extension
    nb_vol = size(values, 2);
    vol = zeros([grid_size, nb_vol], 'single');
    nb_grid = prod(grid_size);
    for k = 1:nb_vol
        vol(mask_indices + (k - 1) * nb_grid) = values(:, k);
    end
    info_nifti.ImageSize = size(vol);
    info_nifti.PixelDimensions = [info_nifti.PixelDimensions(1:3), ones(1, ndims(vol) - 3)];
    info_nifti.Datatype = 'single';
    % niftiwrite leaves an uncompressed copy next to its output, use tempdir
    tmp = tempname;
    niftiwrite(vol, tmp, info_nifti, 'Compressed', true);
    if isfile(tmp + ".nii")
        delete(tmp + ".nii");
    end
    movefile(tmp + ".nii.gz", base + ".nii.gz", 'f');
end
