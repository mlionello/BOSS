function repl_common_mask(ws, folder, files)
% the common mask and the image header of the workspace (files: which of them are needed); a step run on a reference
% results folder, without 02_setup, copies those found next to it (data/results/<folder> -> data/)
    if nargin < 3
        files = ["COMMON_MASK.mat", "nifti_info.mat"];
    end
    beside = fileparts(fileparts(char(folder)));
    for file = string(files)
        target = fullfile(ws.data_dir, file);
        if isfile(target)
            continue
        end
        source = fullfile(beside, file);
        if ~isfile(source)
            error("%s is not in %s and not next to %s: run 02_setup, or copy it from the data folder of the reference.", ...
                file, ws.data_dir, folder);
        end
        copyfile(source, target);
        repl_staged(ws, "mark", file);
        fprintf("copied %s from %s\n", file, beside);
    end
end
