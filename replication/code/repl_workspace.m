function ws = repl_workspace(cfg)
% working copy of the pipeline in replication/workspace/<mode>/
% the code runs there with the inputs linked and its own folders for the outputs, so the
% repository's boss/data and the reference results are never written
    root = cfg.workspace_dir;
    ws.root = root;
    ws.boss_dir = fullfile(root, 'boss');
    ws.code_dir = fullfile(ws.boss_dir, 'code');
    ws.data_dir = fullfile(ws.boss_dir, 'data');
    ws.features_dir = fullfile(ws.data_dir, 'stimuli', 'features');
    ws.res_dir = fullfile(ws.data_dir, 'results');
    ws.qc_dir = fullfile(ws.data_dir, 'voxel_qc');
    ws.missing = strings(1, 0);

    for d = {ws.features_dir, ws.res_dir, fullfile(root, 'external')}
        if ~isfolder(d{1})
            mkdir(d{1});
        end
    end

    % code and settings, copied again at every call
    cd(cfg.repl_dir);
    if isfolder(ws.code_dir)
        warning('off', 'MATLAB:rmpath:DirNotFound');
        rmpath(genpath(ws.code_dir));
        warning('on', 'MATLAB:rmpath:DirNotFound');
        rmdir(ws.code_dir, 's');
    end
    copyfile(fullfile(cfg.repo_root, 'boss', 'code'), ws.code_dir);
    copyfile(fullfile(cfg.repo_root, 'boss', 'constants.m'), ws.boss_dir);
    copyfile(fullfile(cfg.repo_root, 'config.json'), root);

    links = {
        'atlas',        fullfile(ws.data_dir, 'atlas')
        'audio',        fullfile(ws.data_dir, 'stimuli', 'audio')
        'stim_timing',  fullfile(ws.data_dir, 'stimuli', '1D')
        'start_end',    fullfile(ws.data_dir, 'stimuli', 'start_end.csv')
        'dataset_info', fullfile(ws.data_dir, 'dataset_info')
        'web',          fullfile(ws.data_dir, 'web')
        'spm12',        fullfile(root, 'external', 'spm12')
        };
    for i = 1:size(links, 1)
        target = cfg.inputs.(links{i, 1});
        if exist(target, 'file') == 0 && ~isfolder(target)
            ws.missing(end + 1) = string(links{i, 1});
            continue
        end
        repl_link(target, links{i, 2});
    end

    addpath(genpath(ws.code_dir));
    addpath(ws.boss_dir);
    rehash;

    % derivatives: all of them, or the first participants in the quick mode
    deriv_link = fullfile(ws.data_dir, 'derivatives');
    if ~isfolder(cfg.inputs.derivatives)
        ws.missing(end + 1) = "derivatives";
    elseif cfg.quick
        constants_text = fileread(fullfile(ws.boss_dir, 'constants.m'));
        pattern = regexp(constants_text, "file_pattern\s*=\s*'([^']+)'", 'tokens', 'once');
        [~, subjects] = get_nifti_paths(char(cfg.inputs.derivatives), pattern{1});
        subjects = unique(string(subjects), 'stable');
        subjects = subjects(1:min(cfg.n_subjects, numel(subjects)));
        repl_unlink(deriv_link);
        mkdir(deriv_link);
        for s = subjects(:)'
            repl_link(fullfile(cfg.inputs.derivatives, s), fullfile(deriv_link, s));
        end
        fprintf("quick mode: %d participants (%s)\n", numel(subjects), strjoin(subjects, ", "));
    else
        repl_link(cfg.inputs.derivatives, deriv_link);
    end

    cd(ws.code_dir);
    constants();
    global pkg_folder;
    if ~strcmp(char(pkg_folder), char(ws.boss_dir))
        error("constants.m of %s is used, not the workspace one -- remove it from the matlab path.", pkg_folder);
    end
    maxNumCompThreads(cfg.cpus);
    if isempty(which('spm_hrf'))
        ws.missing(end + 1) = "spm12";
    end
    ws.missing = unique(ws.missing, 'stable');
    if ~isempty(ws.missing)
        fprintf("inputs not found (set them in config.json or config.local.json): %s\n", strjoin(ws.missing, ", "));
    end
end
