function repl_stage_env(cfg, ws, what)
% stages the reference intermediates named in REPL_STAGE (comma separated: features, setup, qc, seeds)
    wanted = strtrim(split(string(getenv('REPL_STAGE')), ","));
    if ismember(what, wanted)
        repl_stage(cfg, ws, what);
    end
end
