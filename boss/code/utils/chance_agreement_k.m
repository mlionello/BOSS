function [k_star, T] = chance_agreement_k(flags, q)
% smallest k with more voxels flagged by at least k subjects than by chance
% flags is [voxels x subjects], T has one row per k
arguments
    flags (:,:) logical
    q (1,1) double {mustBePositive} = 0.05
end
    [nb_vox, nb_subj] = size(flags);
    nb_share = sum(flags, 2);
    k = (0:nb_subj)';
    nb_exactly = accumarray(nb_share + 1, 1, [nb_subj + 1, 1]);
    nb_at_least = flipud(cumsum(flipud(nb_exactly)));
    % distribution of the count of flags of a voxel under independence
    chance = 1;
    for s = 1:nb_subj
        rate = mean(flags(:, s));
        chance = conv(chance, [1 - rate, rate]);
    end
    chance = chance(:);
    expected_at_least = nb_vox * flipud(cumsum(flipud(chance)));
    fdr_at_least = min(1, expected_at_least ./ max(nb_at_least, 1));
    k_star = find(fdr_at_least(2:end) <= q, 1);
    if isempty(k_star)
        k_star = NaN;
    end
    T = table(k, nb_exactly, 100 * nb_exactly / nb_vox, nb_at_least, 100 * nb_at_least / nb_vox, nb_vox * chance, ...
        expected_at_least, fdr_at_least, 'VariableNames', ["k", "n_voxels_exactly_k", "pct_mask_exactly_k", ...
        "n_voxels_at_least_k", "pct_mask_at_least_k", "chance_voxels_exactly_k", "chance_voxels_at_least_k", ...
        "fdr_at_least_k"]);
end
