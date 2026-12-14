function common_mask = build_common_mask(paths_nifti, commonmask_path)
% voxels with a non constant time series in the image of every participant
    for sub_i = 1:numel(paths_nifti)
        fprintf("common mask: participant %d/%d\n", sub_i, numel(paths_nifti));
        clear nifti_image  % the previous image is freed before the next is read
        nifti_image = niftiread(paths_nifti{sub_i});
        nifti_image = zscore_inplace(nifti_image);  % same as zscore(nifti_image, 0, 4), less memory

        if sub_i == 1
            common_mask = any(nifti_image, 4);
        else
            common_mask = common_mask .* any(nifti_image, 4);
        end
    end
    save(commonmask_path, 'common_mask', '-v7.3')
end
