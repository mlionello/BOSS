function result = npc_fwe_from_maxstat(X_obs, maxstat)
% npc_fisher_maxstat from the max of each null draw (maxstat [draws x 1])
arguments
    X_obs (1,:) double
    maxstat (:,1) double
end
    nb_draws = numel(maxstat);
    nb_geq = sum(maxstat >= X_obs, 1);

    result = struct();
    result.X_obs = X_obs;
    result.maxstat = maxstat;
    result.pval_fwe = (1 + nb_geq) / (nb_draws + 1);
    % 95, 99 and 99.9 percentile thresholds, as in compute_signflip_test
    result.fivecent = X_obs > prctile(maxstat, 95);
    result.cent = X_obs > prctile(maxstat, 99);
    result.mill = X_obs > prctile(maxstat, 99.9);
end
