function path = repl_masked_folder(cfg, ws, folder, variant)
% folder of the masked group tests of the exclusion rule (group_masked[_npcstd]/<tag>_k<k>): the one 04_voxel_exclusion
% wrote, else the results folder's own; "" if there is none
    name = "group_masked";
    if variant == "npcstd"
        name = "group_masked_npcstd";
    end
    pattern = extractBefore(cfg.mask_rule, "@") + "_k*";
    path = "";
    for root = [string(repl_masked_root(cfg, ws, folder, variant)), string(fullfile(folder, "wscv", name))]
        found = dir(fullfile(root, pattern));
        found = found([found.isdir]);
        if isscalar(found)
            path = string(fullfile(found.folder, found.name));
            return
        end
    end
end
