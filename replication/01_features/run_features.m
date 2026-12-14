function status = run_features()
% 01_features: raw features -> the seven feature families -> the regressors of the pipeline,
% and the reliability of the slider ratings
% FEATURES_FROM=concatdata starts from concatdata_mir_fluct.mat and concatdata_emo.mat instead of the raw features
    cfg = repl_config();
    ws = repl_workspace(cfg);
    out_dir = fullfile(cfg.out_dir, '01_features');
    chk = repl_checks("01_features", out_dir);
    global feature_list;

    from = string(getenv('FEATURES_FROM'));
    if from == ""
        from = "raw";
    end
    raw_dir = cfg.inputs.raw_features;
    optional = strings(1, 0);
    if from == "raw"
        repl_need(ws, ["start_end", "audio", "dataset_info"], "01_features");
        needed = ["soundFeatDict.json", "emoFeatDict.json", "soundFeat_mir.mat", "behavFeatDict_subj.mat"];
        optional = "mir_meta.mat";
    elseif from == "concatdata"
        needed = ["concatdata_mir_fluct.mat", "concatdata_emo.mat"];
    else
        error("FEATURES_FROM is raw or concatdata, not %s.", from);
    end
    for f = needed
        if ~isfile(fullfile(raw_dir, f))
            error("%s is not in inputs.raw_features (%s), see replication/README.md.", f, raw_dir);
        end
    end
    optional = optional(isfile(fullfile(raw_dir, optional)));
    fprintf("features from %s (%s)\n", from, raw_dir);

    % outputs of an earlier run would be taken for inputs by the scripts
    for pattern = ["soundFeat_*_pca.mat", "behavFeatDict_avg.mat"]
        delete_files(fullfile(ws.features_dir, pattern));
    end
    if from == "raw"
        delete_files(fullfile(ws.features_dir, "concatdata_*.mat"));
    end
    for f = [needed, optional]
        repl_link(fullfile(raw_dir, f), fullfile(ws.features_dir, f));
    end

    cd(fullfile(ws.code_dir, 'preprocessing_features'));
    set(0, 'DefaultFigureVisible', 'off');
    if from == "raw"
        run_script('build_data_global');
        run_script('behav_preprocessing');
        run_script('extract_and_save_features');
    end
    run_script('build_acoustic_families');
    run_script('build_emotion_families');
    cd(ws.code_dir);

    ref_dir = cfg.reference.features_dir;
    have_ref = strlength(ref_dir) > 0 && isfolder(ref_dir);
    if from == "raw"
        if have_ref
            check_intermediates(chk, ws, ref_dir, cfg);
        else
            chk.skip("intermediates vs reference", "reference.features_dir not set");
        end
    end

    % families as the pipeline reads them: HRF-convolved and z-scored
    params = get_music_features(struct(), feature_list, 20);
    published = readtable(fullfile(cfg.reference_dir, 'families.csv'), 'TextType', 'string');
    for i = 1:numel(params.feature_names)
        fam = string(params.feature_names{i});
        regressors = params.feature_regressors{i};
        k = size(regressors, 2);
        min_shift = min_shift_from_acf(single(regressors(:, 1, 1)), 0.1, 20);
        row = published(published.family == fam, :);
        chk.equal(fam + ": components retained", k, row.k);
        chk.equal(fam + ": smallest shift of the null (TR)", min_shift, row.min_shift);
        chk.equal(fam + ": shifts of the null", size(regressors, 1) - 2 * min_shift + 1, row.n_null);
    end

    if have_ref
        for fam = string(feature_list)
            mine = load(fullfile(ws.features_dir, "soundFeat_" + fam + "_pca.mat"), fam);
            ref = load(fullfile(ref_dir, "soundFeat_" + fam + "_pca.mat"), fam);
            scores = mine.(fam){1}(:, :, 1);
            ref_scores = ref.(fam){1}(:, :, 1);
            chk.equal(fam + ": components vs reference", size(scores, 2), size(ref_scores, 2));
            if size(scores, 2) == size(ref_scores, 2)
                % the sign of a component is arbitrary
                r = arrayfun(@(c) abs(corr(scores(:, c), ref_scores(:, c))), 1:size(scores, 2));
                chk.within(fam + ": |r| of the components with the reference", min(r), cfg.tol.component_corr_min, 1);
            end
        end
    else
        chk.skip("components vs reference", "reference.features_dir not set");
    end

    check_reliability(chk, cfg, out_dir);
    status = chk.finish();
end

function run_script(name)
% the scripts clear their variables, so they run in a scope of their own
    fprintf("\n--- %s\n", name);
    run(name);
end

function delete_files(pattern)
    for f = dir(pattern)'
        delete(fullfile(f.folder, f.name));
    end
end

function check_intermediates(chk, ws, ref_dir, cfg)
% concatdata and the averaged slider ratings against the reference ones
    for name = ["concatdata_mir_fluct", "concatdata_emo"]
        mine = load(fullfile(ws.features_dir, name + ".mat"));
        ref = load(fullfile(ref_dir, name + ".mat"));
        chk.equal(name + ": descriptors", string(mine.fields(:)), string(ref.fields(:)));
        % the reference of the emotion descriptors holds the same matrix in two slices, the families read the first
        chk.close(name + ": values", mine.concatData, ref.concatData(:, :, 1:size(mine.concatData, 3)), 'abs', 1e-6);
    end
    mine = load(fullfile(ws.features_dir, "behavFeatDict_avg.mat"));
    ref = load(fullfile(ref_dir, "behavFeatDict_avg.mat"));
    flat = @(c) cell2mat(cellfun(@(x) x(:), c(:), 'UniformOutput', false));
    for name = ["avg_data", "std_data", "contrast"]
        chk.close("behavFeatDict_avg " + name, flat(mine.behavFeatDict_avg.(name)), flat(ref.behavFeatDict_avg.(name)), 'abs', 1e-9);
    end
    ref_global = fullfile(fileparts(ref_dir), 'data_global.mat');
    if isfile(ref_global)
        mine = load(fullfile(ws.data_dir, 'stimuli', 'data_global.mat'));
        ref = load(ref_global);
        % the reference file has more columns than the start and end of each excerpt that the pipeline reads, and it
        % adds the end of excerpt 16 (2515.21 s) to run 2, the pipeline the 2515 volumes of run 1; the concatenated
        % features above, which the families use, agree, so run 1 must be equal and run 2 equal up to its offset
        own = mine.data_global;
        stored = ref.data_global(:, 1:2);
        chk.close("data_global run 1 (start, end)", own(1:16, :), stored(1:16, :), 'abs', 1e-9);
        offset = stored(17:32, :) - own(17:32, :);
        chk.close("data_global run 2 (start, end), up to its offset", offset, repmat(offset(1), 16, 2), 'abs', 1e-9);
        chk.info("data_global: offset of run 2 in the reference minus here (s)", offset(1));
    end
end

function check_reliability(chk, cfg, out_dir)
% ICC of the slider ratings of the behavioural study, from its raw responses (python)
    web = cfg.inputs.web;
    inputs = ["responses.tar.gz", "audio_paths.csv", "slider_labels_ita.csv"];
    if ~all(isfile(fullfile(web, inputs)))
        chk.skip("ICC of the sliders", "inputs.web lacks " + strjoin(inputs(~isfile(fullfile(web, inputs))), ", "));
        return
    end
    % matlab's own libraries would shadow the ones of python
    python = "LD_LIBRARY_PATH= python3";
    if system(python + " -c ""import numpy, pandas, statsmodels""") ~= 0
        chk.skip("ICC of the sliders", "python3 with numpy, pandas and statsmodels not found");
        return
    end
    if system(python + " -c ""import tabulate"" 2>/dev/null") ~= 0
        fprintf("python package tabulate not found: the markdown report of the ICC script will fail after its table is written.\n");
    end
    scripts = fullfile(cfg.repo_root, 'boss', 'code', 'preprocessing_features');
    icc_dir = fullfile(out_dir, 'icc');
    system(sprintf('%s "%s" --input-dir "%s" --output-dir "%s"', python, fullfile(scripts, 'consistency_acrss_subjs.py'), web, icc_dir));
    system(sprintf('%s "%s" --features-csv "%s" --output-dir "%s" --n-boot 300 --seed 0', python, ...
        fullfile(scripts, 'slider_dimension_reliability.py'), fullfile(icc_dir, 'participant_song_slider_features.csv'), icc_dir));
    result_file = fullfile(icc_dir, 'slider_dimension_reliability.csv');
    if ~isfile(result_file)
        chk.holds("ICC of the sliders computed", false, "slider_dimension_reliability.csv not written");
        return
    end
    mine = readtable(result_file, 'TextType', 'string');
    published = readtable(fullfile(cfg.reference_dir, 'slider_icc.csv'), 'TextType', 'string');
    [found, at] = ismember(published.slider, mine.slider);
    chk.holds("ICC of the sliders: all sliders found", all(found), strjoin(published.slider(~found), ", "));
    chk.close("ICC(2,k) of the sliders", mine.icc2_k(at(found)), published.icc2_k(found), 'abs', cfg.tol.icc_abs);
    anger = published.slider == "Rabbia";
    chk.within("ICC(2,k) of the other nine sliders (0.66-0.92)", mine.icc2_k(at(found & ~anger)), 0.655, 0.925);
    chk.within("ICC(2,k) of anger (0.05)", mine.icc2_k(at(found & anger)), 0.04, 0.06);
end
