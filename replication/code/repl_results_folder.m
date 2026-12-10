function folder = repl_results_folder(cfg, ws, source, required)
% results folder of the seed: the workspace one (made by 02_setup) or the reference one
% without a source, the steps that only read take REPL_SOURCE (workspace by default) and REPL_RESULTS
% (any folder); with a source named, that one is returned
    use_environment = nargin < 3 || strlength(source) == 0;
    if use_environment
        source = cfg.source;
    end
    if nargin < 4
        required = true;
    end
    folder = "";
    if use_environment && strlength(cfg.results_override) > 0
        if ~isfolder(cfg.results_override)
            error("REPL_RESULTS=%s is not a folder.", cfg.results_override);
        end
        folder = cfg.results_override;
        return
    end

    if source == "reference"
        if strlength(cfg.reference.results_root) == 0
            if required
                error("set reference.results_root in replication/config.local.json for the reference results.");
            end
            return
        end
        root = cfg.reference.results_root;
        pattern = sprintf(cfg.reference.results_pattern, cfg.seed, cfg.target_model);
    else
        root = ws.res_dir;
        pattern = "*" + cfg.folder_suffix;
    end
    found = dir(fullfile(root, pattern));
    found = found([found.isdir]);
    if isempty(found)
        if required
            error("no results folder %s in %s -- run the earlier steps, or set reference.results_root.", pattern, root);
        end
        return
    end
    [~, order] = sort([found.datenum], 'descend');
    folder = string(fullfile(root, found(order(1)).name));
end
