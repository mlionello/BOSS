rng(42);

pa_niter = 200;
pa_pctile = 95;
pa_min_shift = 180;

addpath('../..');
constants();
global features_path;
feat_folder = features_path;

% rated and predicted emotion descriptors, from extract_and_save_features.m
s = load(fullfile(feat_folder, "concatdata_emo.mat"), "concatData", "fields");
fields = string(s.fields);
D = s.concatData(:, :, 1);
T = size(D, 1);

slider = [1:8, 10];  % anger left out (floor reliability)
slider_label = ["Wonder", "Joy", "Tenderness", "Melancholy", "Sadness", "Calm", "Power", "Tension", "Anger", "Fear"];
domains = struct();
domains.rated = "avg_databehav_avg_" + slider;
% essentia classes are non_sad, sad: model_sad_1 is the probability of sad
domains.predicted = ["model_deamVA_0essemo_avg", "model_deamVA_1essemo_avg", ...
    "model_happy_0essemo_avg", "model_sad_1essemo_avg", "model_aggressive_0essemo_avg"];
labels = struct();
labels.rated = slider_label(slider);
labels.predicted = ["DEAM_0", "DEAM_1", "happy", "sad", "aggressive"];

X = struct();
for dom = string(fieldnames(domains))'
    [present, idx] = ismember(domains.(dom), fields);
    if ~all(present)
        error("not in concatdata_emo.mat: %s", ...
            strjoin(domains.(dom)(~present), ", "));
    end
    X.(dom) = zscore(D(:, idx), 0, 1);
end

% acoustic families regressed out of the *_res ones
acoustic = ["ac_loudness", "ac_spectral", "ac_rhythmic_res"];
% family, domain, families that are regressed out of it
recipe = {
    "emo_rated",         "rated",     strings(1, 0)
    "emo_predicted",     "predicted", strings(1, 0)
    "emo_rated_res",     "rated",     acoustic
    "emo_predicted_res", "predicted", acoustic
    };

for r = 1:size(recipe, 1)
    [name, dom, cond] = recipe{r, :};
    Xf = X.(dom);
    if ~isempty(cond)
        C = ones(T, 1);
        for c = cond
            a = load(fullfile(feat_folder, "soundFeat_" + c + "_pca.mat"), c);
            a = a.(c);
            C = [C, a{1}(:, :, 1)];
        end
        Xf = zscore(Xf - C * (C \ Xf), 0, 1);
    end

    [coeff, score, latent, ~, explained] = pca(Xf);
    k = parallel_analysis_circshift(Xf, latent, pa_niter, pa_pctile, pa_min_shift);

    fprintf('%-18s %d descriptors -> k = %d (%.1f%% of variance)%s\n', name, size(Xf, 2), k, ...
        sum(explained(1:k)), conditioned_text(cond));
    for c = 1:k
        fprintf('    PC%d (%.0f%%): %s\n', c, explained(c), ...
            strjoin(compose("%s %+.2f", labels.(dom)', coeff(:, c)), ', '));
    end

    out = struct();
    out.featureNames = {name};
    out.(name) = {repmat(score(:, 1:k), [1, 1, 2])};
    out.(name + "_coeff") = {coeff(:, 1:k)};
    out.(name + "_expl") = {explained};
    out.(name + "_latent") = {latent};
    out.(name + "_raw") = Xf;
    out.(name + "_fields") = domains.(dom);
    out.(name + "_conditioned_on") = cond;
    save(fullfile(feat_folder, "soundFeat_" + name + "_pca.mat"), '-struct', 'out', '-v7.3');
end

function txt = conditioned_text(cond)
    if isempty(cond)
        txt = "";
    else
        txt = ", orthogonal to " + strjoin(cond, " + ");
    end
end

function nb_retain = parallel_analysis_circshift(X, obs_eig, nb_iter, pctile, min_shift)
% same as in build_acoustic_families.m
    [n, p] = size(X);
    null_eigs = nan(nb_iter, numel(obs_eig));
    for it = 1:nb_iter
        Xs = X;
        for c = 1:p
            Xs(:, c) = circshift(X(:, c), randi([min_shift, n - min_shift]));
        end
        [~, ~, latent_s] = pca(Xs);
        k = min(numel(latent_s), numel(obs_eig));
        null_eigs(it, 1:k) = latent_s(1:k);
    end
    first_below = find(obs_eig(:) <= prctile(null_eigs, pctile, 1)', 1, 'first');
    if isempty(first_below)
        nb_retain = numel(obs_eig);
    else
        nb_retain = max(first_below - 1, 1);
    end
end
