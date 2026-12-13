function asked = repl_stage_env(cfg, ws, what)
% stages the reference intermediates named in REPL_STAGE (comma separated: features, setup, qc, seeds); asked is true
% when what is one of them
    wanted = strtrim(split(string(getenv('REPL_STAGE')), ","));
    asked = ismember(what, wanted);
    if asked
        repl_stage(cfg, ws, what);
    end
end
