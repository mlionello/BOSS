function roi2D = extract2DRois(indices, nifti_image)
    nb_vx = prod(size(nifti_image, 1:3));
    T = size(nifti_image, 4);

    data2D = reshape(nifti_image, nb_vx, T);
    roi2D = data2D(indices, :).';  % time x voxels
end
