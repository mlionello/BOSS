function result = npc_fisher_maxstat(X_obs, X_null)
% family-wise test of the Fisher statistic X_obs [1 x centers]
% against the max over centers of each null draw, X_null [draws x centers]
arguments
    X_obs (1,:) double
    X_null (:,:) {mustBeNumeric}
end
    assert(size(X_null, 2) == numel(X_obs), "X_null has %d centers, X_obs %d.", size(X_null, 2), numel(X_obs));
    % thresholds are in npc_fwe_from_maxstat
    result = npc_fwe_from_maxstat(X_obs, double(max(X_null, [], 2)));
end
