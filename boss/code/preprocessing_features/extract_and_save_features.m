maxNumCompThreads(6);
stimfeatpath = "../../data/stimuli/features";

audioPath = fullfile(stimfeatpath, '../audio');
stimuliOrderFiles = { ...
    '../../data/dataset_info/sub-02_task-listen_run-01_bold-v_tasks_order.1D', ...
    '../../data/dataset_info/sub-02_task-listen_run-02_bold-v_tasks_order.1D' ...
};

load(fullfile(stimfeatpath, '../data_global.mat'), 'data_global')

ess_feat = jsondecode(fileread(fullfile(stimfeatpath, 'soundFeatDict.json')));
ess_emo = jsondecode(fileread(fullfile(stimfeatpath, 'emoFeatDict.json')));
fields2rm = {'global_onset_time', 'global_offset_time', 'frame_start_time', 'frame_end_time'};
for f = fields2rm
    if contains(f, fieldnames(ess_feat))
        ess_feat_meta.(f{1}) = ess_feat.(f{1});
        ess_feat = rmfield(ess_feat, f{1});
    end
end
for f = fields2rm
    if contains(f, fieldnames(ess_emo))
        ess_emo_meta.(f{1}) = ess_emo.(f{1});
        ess_emo = rmfield(ess_emo, f{1});
    end
end

essentia_fields = fieldnames(ess_feat);

    %% ISMIR Extractor
    if ~exist('../../data/stimuli/features/mir_meta.mat', 'file')
        ismirExtractor = MirExtractor(audioPath, stimuliOrderFiles);
        save('../../data/stimuli/features/mir_meta', 'ismirExtractor', '-v7.3');
    else
        load(fullfile(stimfeatpath, 'mir_meta.mat'), 'ismirExtractor')
    end

    if ~exist('../../data/stimuli/features/soundFeat_mir.mat', 'file')
        [mir_raw, mir_avg, mir_std, mir_std_long, durations] = ismirExtractor.extract_features();
        featureNames = ismirExtractor.featureNames;
        save('../../data/stimuli/features/soundFeat_mir', 'mir_raw', 'mir_avg', 'mir_std', 'mir_std_long', 'durations', 'featureNames', '-v7.3');
    else
        load(fullfile(stimfeatpath, 'soundFeat_mir.mat'), 'mir_raw', 'mir_avg', 'mir_std', 'mir_std_long', 'durations', 'featureNames');
    end

    for field = 1: numel(essentia_fields)
        field_name = essentia_fields{field};
        [ess_feat_avg.(field_name),...
            ess_feat_std.(field_name),...
            ess_feat_std_long.(field_name) ]= cellfun(@(x,y) MirExtractor.get_avg_per_sec(x, y(1)), ess_feat.(field_name), num2cell(durations)', 'UniformOutput', false);
    end

    mir_and_ess = struct();
    for field = 1: numel(essentia_fields)
        field_name = essentia_fields{field};
        mir_and_ess.(field_name + "ess_avg") = ess_feat_avg.(field_name);
        mir_and_ess.(field_name + "ess_std") = ess_feat_std.(field_name);
        mir_and_ess.(field_name + "ess_stdlong") = ess_feat_std_long.(field_name);
    end
    for field = 1: numel(featureNames)
        field_name = featureNames{field};
        mir_and_ess.(field_name + "mir_avg") = mir_avg.(field_name);
        mir_and_ess.(field_name + "mir_std") = mir_std.(field_name);
        mir_and_ess.(field_name + "mir_stdlong") = mir_std_long.(field_name);
    end

    fields = fieldnames(mir_and_ess);
    for k = 1:numel(fields)
        field = fields{k};
        for  i = 1:numel(mir_and_ess.(field))
            mir_and_ess.(field){i}(isnan(mir_and_ess.(field){i}))=0;
        end
    end

    [mir_pca_coeff{1}, mir_pca{1}, mir_pca_latent{1}, mir_pca_expl{1}, fields, concatData] = ismirExtractor.get_pca_between_fields(mir_and_ess, data_global);
    save('../../data/stimuli/features/concatdata_mir_fluct', 'concatData', 'fields');
    featureNames = {"mir_pca2"};

%% Behavioural Extractor
if false || ~exist('../../data/stimuli/features/soundFeat_emo_pca.mat', 'file')
    if ~exist('../../data/stimuli/features/mir_meta.mat', 'file')
        ismirExtractor = MirExtractor(audioPath, stimuliOrderFiles);
        save('../../data/stimuli/features/mir_meta', 'ismirExtractor', '-v7.3');
    else
        load(fullfile(stimfeatpath, 'mir_meta.mat'), 'ismirExtractor')
    end

    if ~exist('../../data/stimuli/features/soundFeat_mir.mat', 'file')
        [~, ~, ~, ~, durations] = ismirExtractor.extract_features();
    else
        load(fullfile(stimfeatpath, '/soundFeat_mir.mat'), 'durations');
    end

    emo_fields = fieldnames(ess_emo);

    for field = 1: numel(emo_fields)
        field_name = emo_fields{field};
        [ess_emo_avg.(field_name),...
            ess_emo_std.(field_name),...
            ess_emo_std_long.(field_name) ]= cellfun(@(x,y) MirExtractor.get_avg_per_sec(x, y(1)), ess_emo.(field_name), num2cell(durations)', 'UniformOutput', false);
    end

    load(fullfile(stimfeatpath, '/behavFeatDict_avg'), 'behavFeatDict_avg')
    behav_fields = fieldnames(behavFeatDict_avg);
    essemo_fields = fieldnames(ess_emo);
    for field = 1: numel(behav_fields)
        field_name = behav_fields{field};
        [behav_avg.(field_name),...
            behav_std.(field_name),...
            behav_std_long.(field_name) ]= cellfun(@(x,y) MirExtractor.get_avg_per_sec(x, y(1)), behavFeatDict_avg.(field_name)', num2cell(durations)', 'UniformOutput', false);
    end

    emo_combined = struct();
    for field = 1: numel(essemo_fields)
        field_name = essemo_fields{field};
        emo_combined.(field_name + "essemo_avg") = cellfun(@(x) repmat(x, 1, 1, 2), ess_emo_avg.(field_name), 'UniformOutput', false);
    end
    for field = 1: numel(behav_fields)
        field_name = behav_fields{field};
        for sub_feat = 1: size(behav_avg.(field_name){1},2)
            emo_combined.(field_name + "behav_avg_"+ sub_feat) = cellfun(@(x) x(:,sub_feat,:), behav_avg.(field_name), 'UniformOutput', false);
        end
    end

    [emo_pca_coeff{1}, emo_pca{1}, emo_pca_latent{1}, emo_pca_expl{1}, fields, concatData] = ismirExtractor.get_pca_between_fields(emo_combined, data_global);
    save('../../data/stimuli/features/concatdata_emo', 'concatData', 'fields');
    featureNames = {"emo_pca"};
    save('../../data/stimuli/features/soundFeat_emo_pca', 'durations', 'emo_pca', 'emo_pca_expl', 'emo_pca_coeff', 'emo_pca_latent', 'featureNames', '-v7.3');
end
