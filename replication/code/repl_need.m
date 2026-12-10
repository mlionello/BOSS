function repl_need(ws, inputs, step)
% stops with a clear message when an input of the step is not available
    missing = intersect(string(inputs), ws.missing);
    if ~isempty(missing)
        error("%s needs %s, not found: set inputs.<name> in replication/config.json or config.local.json.", ...
            step, strjoin(missing, ", "));
    end
end
