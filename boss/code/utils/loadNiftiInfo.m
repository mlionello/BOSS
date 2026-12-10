function [info_nifti, paths_nifti, sublist] = loadNiftiInfo(output_folder)
    global data_path deriv_path file_pattern;

    % the scan of deriv_path is slow, keep it for the next calls
    persistent cached_deriv_path cached_file_pattern cached_paths_nifti cached_sublist;
    if isequal(cached_deriv_path, deriv_path) && isequal(cached_file_pattern, file_pattern)
        paths_nifti = cached_paths_nifti;
        sublist = cached_sublist;
    else
        [paths_nifti, sublist] = get_nifti_paths(deriv_path, file_pattern);
        cached_deriv_path = deriv_path;
        cached_file_pattern = file_pattern;
        cached_paths_nifti = paths_nifti;
        cached_sublist = sublist;
    end

    info_file = fullfile(data_path, 'nifti_info.mat');
    if exist(info_file, 'file')
        load(info_file, 'info_nifti');
    else
        info_nifti = niftiinfo(paths_nifti{1});
        save(info_file, 'info_nifti');
    end
end
