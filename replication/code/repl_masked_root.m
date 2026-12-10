function root = repl_masked_root(cfg, ws, folder, variant)
% where the masked group tests of a results folder are written: in the folder itself when it is the workspace's own,
% in replication/out when it is a reference folder, which is never written
    name = "group_masked";
    if variant == "npcstd"
        name = "group_masked_npcstd";
    end
    if startsWith(string(folder), string(ws.res_dir) + filesep)
        root = fullfile(folder, "wscv", name);
    else
        root = fullfile(cfg.out_dir, "04_voxel_exclusion", name);
    end
end
