function cfg = repl_config()
% settings of the replication: replication/config.json, with config.local.json on top if it exists
% environment: QUICK=1 reduced sizes, REPL_SOURCE=reference reads a reference results folder,
% REPL_RESULTS=<folder> uses that results folder
    here = fileparts(mfilename('fullpath'));
    repl_dir = fileparts(here);
    cfg = jsondecode(fileread(fullfile(repl_dir, 'config.json')));
    local_file = fullfile(repl_dir, 'config.local.json');
    if isfile(local_file)
        cfg = merge_structs(cfg, jsondecode(fileread(local_file)));
    end

    cfg.repl_dir = repl_dir;
    cfg.repo_root = fileparts(repl_dir);
    quick = ~ismember(string(getenv('QUICK')), ["", "0"]);
    cfg.mode = "full";
    if quick
        cfg.mode = "quick";
    end
    sizes = cfg.(char(cfg.mode));
    cfg = rmfield(cfg, ["full", "quick"]);
    cfg.quick = quick;
    cfg.n_subjects = sizes.n_subjects;
    cfg.n_npc_draws = sizes.n_npc_draws;
    cfg.calibration_subjects = sizes.calibration_subjects;
    cfg.calibration_centers = sizes.calibration_centers;

    cfg.source = string(getenv('REPL_SOURCE'));
    if cfg.source == ""
        cfg.source = "workspace";
    end
    if ~ismember(cfg.source, ["workspace", "reference"])
        error("REPL_SOURCE must be workspace or reference, not %s.", cfg.source);
    end
    cfg.results_override = resolve(string(getenv('REPL_RESULTS')), cfg.repo_root);

    cfg.seed = string(cfg.seed);
    cfg.channel = string(cfg.channel);
    cfg.target_model = string(cfg.target_model);
    cfg.families = reshape(string(cfg.families), 1, []);
    cfg.mask_rule = string(cfg.mask_rule);
    cfg.roi1_pattern = string(cfg.roi1_pattern);

    model_class = containers.Map(["pca2sphere", "mean2mean"], ["Searchlight_CanonCorr_pca2sphere", "Searchlight_Corr_mean2mean"]);
    cfg.model_class = string(model_class(char(cfg.target_model)));
    cfg.seed_name = cfg.seed + "_" + string(cfg.seed_tag);
    cfg.folder_suffix = "_" + cfg.seed_name + "_WSCV_" + cfg.target_model;

    % channel "left" is fitted with the right seed, "right" with the left one
    cfg.hemisphere = "R";
    cfg.published_side = "Right";
    if cfg.channel == "right"
        cfg.hemisphere = "L";
        cfg.published_side = "Left";
    end
    cfg.seed_label = cfg.seed_name + "_" + cfg.hemisphere;
    cfg.published_label = cfg.published_side + " " + cfg.seed + "_fam2";

    cfg.workspace_dir = fullfile(resolve(string(cfg.workspace), cfg.repo_root), char(cfg.mode));
    cfg.out_dir = fullfile(resolve(string(cfg.output), cfg.repo_root), char(cfg.mode));
    cfg.reference_dir = fullfile(repl_dir, 'reference');

    for name = string(fieldnames(cfg.inputs))'
        cfg.inputs.(name) = resolve(string(cfg.inputs.(name)), cfg.repo_root);
    end
    for name = ["results_root", "features_dir", "voxel_qc_dir", "seed_series_dir"]
        cfg.reference.(name) = resolve(string(cfg.reference.(name)), cfg.repo_root);
    end
    cfg.reference.results_pattern = string(cfg.reference.results_pattern);
    cfg.tol = cfg.tolerances;
end

function p = resolve(p, root)
% absolute path from a path relative to the repository, "" stays empty
    if strlength(p) == 0
        return
    end
    if startsWith(p, "~")
        p = string(getenv('HOME')) + extractAfter(p, 1);
    end
    if ~startsWith(p, "/")
        p = string(fullfile(root, p));
    end
    p = string(regexprep(p, '/+$', ''));
end

function a = merge_structs(a, b)
% fields of b over those of a, nested structs field by field
    for name = string(fieldnames(b))'
        if isfield(a, name) && isstruct(a.(name)) && isstruct(b.(name))
            a.(name) = merge_structs(a.(name), b.(name));
        else
            a.(name) = b.(name);
        end
    end
end
