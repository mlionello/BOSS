clearvars
load('../../data/stimuli/features/behavFeatDict_subj.mat', 'behavFeatDict_subj');

% behavFeatDict_subj is [features x participants x songs x timepoints]
num_features = size(behavFeatDict_subj, 1);
num_participants = size(behavFeatDict_subj, 2);
num_songs = 32;  % 2 runs x 16 excerpts
max_timepoints = size(behavFeatDict_subj, 4);

maxnumsecs = ceil(max_timepoints/10);

for s = 1:num_songs
    num_sec_song(s) = 0;
    sub_tmp = 1;
    while num_sec_song(s) == 0
        num_sec_song(s) = ceil(sum(~isnan(behavFeatDict_subj(1,sub_tmp,s,:)), 4)/10);
        sub_tmp = sub_tmp + 1;
    end
end

for i = 1:maxnumsecs
    init = (i-1)*10+1;
    endit = min(init+10, max_timepoints);
    data(:,:,:,i) = mean(behavFeatDict_subj(:,:,:,init:endit), 4, 'omitnan');
end

for s = 1:num_songs
    max_data = max(data(:,:,s,:), [], [1, 4], 'omitnan');
    min_data = min(data(:,:,s,:), [], [1, 4], 'omitnan');
    norm_data = (data - min_data)./( max_data - min_data);
    avg_data{1,s} = repmat(squeeze(mean(norm_data(:,:,s,1:num_sec_song(s)), 2, 'omitnan'))', [1, 1, 2]);

    std_data{1,s} = repmat(squeeze(std(norm_data(:,:,s,1:num_sec_song(s)), 0, 2, 'omitnan'))', [1, 1, 2]);

    for f = 1: size(avg_data{1,s}, 2)
        data_tmp = avg_data{1,s}(:,:,1);
        data_tmp(:, f) = [];
        contrast{1,s}(:, f, :) = repmat(abs(avg_data{1,s}(:, f, 1) - max(data_tmp, [], 2)), [1 1 2]);
    end

end

figure
for s = 1:16
    subplot(2, 8, s)
    plot(squeeze(avg_data{1,s}(:,:,1)));
end

behavFeatDict_avg = struct('avg_data', {avg_data}, 'std_data', {std_data}, 'contrast', {contrast});
save('../../data/stimuli/features/behavFeatDict_avg', 'behavFeatDict_avg')
