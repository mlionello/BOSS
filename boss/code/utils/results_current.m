function [current, T, why] = results_current(summary_file, input_files, key_columns, required_keys, opts)
% true when summary_file is newer than input_files and has all required_keys
% T is the summary table, why the reason when not current
arguments
    summary_file (1,1) string
    input_files (1,:) string
    key_columns (1,:) string
    required_keys (:,1) string
    opts.row_filter = []
end

    current = false;
    T = table();
    d = dir(summary_file);
    if isempty(d)
        why = "no " + summary_file;
        return
    end
    for f = input_files
        di = dir(f);
        if isempty(di)
            why = "input missing: " + f;
            return
        end
        if di.datenum > d.datenum
            why = "input newer than the summary: " + f;
            return
        end
    end
    T = readtable(summary_file, 'TextType', 'string', 'Delimiter', ',');
    if ~all(ismember(key_columns, string(T.Properties.VariableNames)))
        why = "summary lacks columns [" + strjoin(setdiff(key_columns, string(T.Properties.VariableNames)), ", ") + "]";
        return
    end
    rows = T;
    if ~isempty(opts.row_filter)
        rows = T(opts.row_filter(T), :);
    end
    have = strings(height(rows), 1);
    for c = key_columns
        part = string(rows.(c));
        if c == key_columns(1)
            have = part;
        else
            have = have + "|" + part;
        end
    end
    missing = required_keys(~ismember(required_keys, have));
    if ~isempty(missing)
        why = sprintf("summary lacks %d of %d rows (e.g. %s)", numel(missing), numel(required_keys), missing(1));
        return
    end
    current = true;
    why = "";
end
