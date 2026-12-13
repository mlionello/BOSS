function out = repl_staged(ws, action, item, cfg, asked)
% copies of the reference in the working copy, listed in data/staged_from_reference.txt (paths relative to data/)
%   mark  adds item to the list, after the copy is made
%   has   true when item is on the list
%   drop  deletes item when it is on the list and asked is false (the call did not ask for it with REPL_STAGE), so
%         that the step computes it from the images; a step run on a reference results folder (REPL_SOURCE=reference,
%         REPL_RESULTS) keeps its copies
    list_file = fullfile(ws.data_dir, 'staged_from_reference.txt');
    items = strings(0, 1);
    if isfile(list_file)
        items = splitlines(string(strtrim(fileread(list_file))));
        items = items(items ~= "");
    end
    item = string(item);
    listed = any(item == items);
    out = false;

    switch action
        case "mark"
            if ~listed
                write_list(list_file, [items; item]);
            end

        case "has"
            out = listed;

        case "drop"
            own = cfg.source == "workspace" && strlength(cfg.results_override) == 0;
            if listed && own && ~asked
                target = fullfile(ws.data_dir, item);
                if isfolder(target)
                    rmdir(target, 's');
                    out = true;
                elseif isfile(target)
                    delete(target);
                    out = true;
                end
                write_list(list_file, items(~(items == item | startsWith(items, item + "/"))));
                if out
                    fprintf("%s was copied from the reference by an earlier run, it is computed from the images now\n", item);
                end
            end

        otherwise
            error("unknown action %s", action);
    end
end

function write_list(file, items)
    if isempty(items)
        if isfile(file)
            delete(file);
        end
        return
    end
    fid = fopen(file, 'w');
    fprintf(fid, '%s\n', items);
    fclose(fid);
end
