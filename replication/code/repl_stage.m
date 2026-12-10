function repl_stage(cfg, ws, what)
% copies intermediates of the reference into the workspace, to start a step without the earlier ones
%   features  the soundFeat_<family>_pca.mat files of reference.features_dir
%   setup     params.mat, masks.mat and the common mask of the reference results folder, as a results folder
%   qc        the voxel quality control metrics of reference.voxel_qc_dir
%   seeds     the seed time series (seeds.mat and one file per participant) of reference.seed_series_dir
% the reference itself is only read
    global feature_list;
    switch what
        case "features"
            need_folder(cfg.reference.features_dir, "reference.features_dir");
            for fam = string(feature_list)
                file = "soundFeat_" + fam + "_pca.mat";
                copyfile(fullfile(cfg.reference.features_dir, file), fullfile(ws.features_dir, file));
            end
            fprintf("staged %d family files from %s\n", numel(feature_list), cfg.reference.features_dir);

        case "setup"
            ref = repl_results_folder(cfg, ws, "reference");
            existing = dir(fullfile(ws.res_dir, "*" + cfg.folder_suffix));
            if ~isempty(existing)
                fprintf("results folder %s exists, nothing staged\n", existing(1).name);
                return
            end
            dst = fullfile(ws.res_dir, string(datetime('now', 'Format', 'yyyyMMdd_HHmmss')) + "_" + cfg.folder_suffix);
            mkdir(dst);
            for file = ["params.mat", "masks.mat"]
                copyfile(fullfile(ref, file), fullfile(dst, file));
            end
            for nifti = dir(fullfile(ref, "mask*.nii*"))'
                copyfile(fullfile(nifti.folder, nifti.name), fullfile(dst, nifti.name));
            end
            ref_data = fileparts(fileparts(ref));
            for file = ["COMMON_MASK.mat", "nifti_info.mat"]
                if isfile(fullfile(ref_data, file))
                    copyfile(fullfile(ref_data, file), fullfile(ws.data_dir, file));
                end
            end
            fprintf("staged %s as %s\n", ref, dst);

        case "qc"
            need_folder(cfg.reference.voxel_qc_dir, "reference.voxel_qc_dir");
            copyfile(cfg.reference.voxel_qc_dir, ws.qc_dir);
            fprintf("staged voxel quality control from %s\n", cfg.reference.voxel_qc_dir);

        case "seeds"
            need_folder(cfg.reference.seed_series_dir, "reference.seed_series_dir");
            copyfile(cfg.reference.seed_series_dir, fullfile(ws.qc_dir, 'seeds'));
            fprintf("staged seed time series from %s\n", cfg.reference.seed_series_dir);

        otherwise
            error("unknown stage %s", what);
    end
end

function need_folder(folder, setting)
    if strlength(folder) == 0 || ~isfolder(folder)
        error("%s is not set or not a folder, see replication/README.md.", setting);
    end
end
