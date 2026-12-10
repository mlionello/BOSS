rng(42);

% parallel analysis with circularly shifted columns
pa_niter = 200;
pa_pctile = 95;
pa_min_shift = 180;

addpath('../..');
constants();
global features_path;
feat_folder = features_path;

% mir and essentia descriptors, from extract_and_save_features.m
s = load(fullfile(feat_folder, "concatdata_mir_fluct.mat"), "concatData", "fields");
fields = string(s.fields);
D = s.concatData(:, :, 1);
T = size(D, 1);
col = @(name) D(:, fields == name);

floor_pos = @(x) max(x, 1e-12);
fluct = [col("fluctuationmir_avg_17"), col("fluctuationmir_avg_25"), col("fluctuationmir_avg_102")];
fluct_total = floor_pos(sum(abs(fluct), 2));
% descriptors made from other descriptors
derived = struct();
derived.fluct_share_17 = fluct(:, 1) ./ fluct_total;
derived.fluct_share_25 = fluct(:, 2) ./ fluct_total;
derived.fluct_share_102 = fluct(:, 3) ./ fluct_total;
derived.roughness_per_energy = log(floor_pos(col("roughnessmir_avg"))) - 2 * log(floor_pos(col("rmsmir_avg")));
derived.flux_per_energy = log(floor_pos(col("fluxmir_avg"))) - log(floor_pos(col("rmsmir_avg")));

% descriptors of each domain
domains = struct();
domains.loudness = ["loudnessess_avg", "loudnessess_stdlong", "mfcc_coeffs0ess_avg"];
domains.spectral = ["centroidess_avg", "spreadmir_avg", "rolloffess_avg", "brightnessmir_avg", "flatnessmir_avg", ...
    "entropymir_avg", "inharmonicitymir_avg", "irregularitymir_avg", ...
    "mfcc_coeffs" + (1:12) + "ess_avg", "spectral_contrast" + (1:5) + "ess_avg", ...
    "roughness_per_energy", "flux_per_energy"];
domains.rhythmic = ["fluct_share_17", "fluct_share_25", "fluct_share_102", ...
    "fluctuation_peakmir_avg", "fluctuation_centroid_entropymir_avg"];

X = struct();
for dom = string(fieldnames(domains))'
    X.(dom) = descriptor_matrix(domains.(dom), derived, col, T);
end

% family, domain, families that are regressed out of it
recipe = {
    "ac_loudness",     "loudness", strings(1, 0)
    "ac_spectral",     "spectral", "ac_loudness"
    "ac_rhythmic_res", "rhythmic", ["ac_loudness", "ac_spectral"]
    };

scores = struct();
for r = 1:size(recipe, 1)
    [name, dom, cond] = recipe{r, :};
    Xf = X.(dom);
    if ~isempty(cond)
        C = [ones(T, 1), cell2mat(arrayfun(@(c) scores.(c), cond, 'UniformOutput', false))];
        Xf = zscore(Xf - C * (C \ Xf), 0, 1);
    end

    % keep the components above the shifted null
    [coeff, score, latent, ~, explained] = pca(Xf);
    k = parallel_analysis_circshift(Xf, latent, pa_niter, pa_pctile, pa_min_shift);
    scores.(name) = score(:, 1:k);

    fprintf('%-16s %2d descriptors -> k = %d (%.1f%% of variance)%s\n', name, size(Xf, 2), k, ...
        sum(explained(1:k)), conditioned_text(cond));
    for c = 1:k
        [~, top] = sort(abs(coeff(:, c)), 'descend');
        top = top(1:min(4, numel(top)));
        fprintf('    PC%d (%.0f%%): %s\n', c, explained(c), ...
            strjoin(compose("%s %+.2f", domains.(dom)(top)', coeff(top, c)), ', '));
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
    out_file = fullfile(feat_folder, "soundFeat_" + name + "_pca.mat");
    save(out_file, '-struct', 'out', '-v7.3');
end

function Xd = descriptor_matrix(names, derived, col, T)
% z-scored descriptors, missing values replaced by the median
    Xd = zeros(T, numel(names));
    for i = 1:numel(names)
        if isfield(derived, names(i))
            x = derived.(names(i));
        else
            x = col(names(i));
        end
        if size(x, 2) ~= 1
            error("descriptor '%s' not found", names(i));
        end
        x(~isfinite(x)) = median(x(isfinite(x)));
        Xd(:, i) = x;
    end
    Xd = zscore(Xd, 0, 1);
end

function txt = conditioned_text(cond)
    if isempty(cond)
        txt = "";
    else
        txt = ", orthogonal to " + strjoin(cond, " + ");
    end
end

function nb_retain = parallel_analysis_circshift(X, obs_eig, nb_iter, pctile, min_shift)
% components with eigenvalue above the percentile of the shifted null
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
