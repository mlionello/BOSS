function [V_run, rho_x, rho_pair] = seed_locking_runs(P, F, run_lengths)
% seed locking within each run and from run to run, at every circular lag
% V_run: Pillai trace per run, rho_pair(s+1, r, q): correlation in run q of the
% first canonical pair fitted in run r, rho_x: mean of rho_pair over r ~= q
arguments
    P (:,:) double
    F (:,:) double
    run_lengths (1,:) double {mustBePositive, mustBeInteger}
end
    [T, m] = size(P);
    k = size(F, 2);
    if size(F, 1) ~= T || sum(run_lengths) ~= T
        error("P (%d), F (%d) and the runs (%d) must have the same number of time points.", ...
            T, size(F, 1), sum(run_lengths));
    end
    nb_runs = numel(run_lengths);
    offsets = [0, cumsum(run_lengths(1:end - 1))];
    % covariance of the shifted family within a run, from cumulative sums
    F2 = [F; F];
    S1 = [zeros(1, k); cumsum(F2, 1)];
    S2 = [zeros(1, k, k); cumsum(reshape(F2, 2 * T, k, 1) .* reshape(F2, 2 * T, 1, k), 1)];
    lags = (0:T - 1)';
    runs = cell(1, nb_runs);
    V_run = zeros(T, nb_runs);
    for r = 1:nb_runs
        n = run_lengths(r);
        idx = offsets(r) + (1:n);
        Y = zeros(T, m);
        Y(idx, :) = P(idx, :) - mean(P(idx, :), 1);
        % cross products of the seed with each regressor at every lag
        Yhat = fft(Y);
        A = zeros(m, k, T);
        for a = 1:k
            M = ifft(Yhat .* conj(fft(F(:, a))), [], 1, 'symmetric');
            A(:, a, :) = reshape(M.', m, 1, T);
        end
        u0 = mod(offsets(r) - lags, T) + 1;
        s1 = S1(u0 + n, :) - S1(u0, :);
        s2 = reshape(S2(u0 + n, :, :) - S2(u0, :, :), T, k, k);
        G = permute(s2, [2 3 1]) - reshape(s1.', k, 1, T) .* reshape(s1.', 1, k, T) / n;
        Syy = Y(idx, :)' * Y(idx, :);
        Wy = inv_sqrt(Syy);
        [Vg, Dg] = pageeig((G + pagetranspose(G)) / 2);
        d = reshape(Dg(repmat(logical(eye(k)), 1, 1, T)), 1, k, T);
        Wf = pagemtimes(Vg ./ sqrt(max(d, eps * max(d, [], 2))), 'none', Vg, 'transpose');
        K = pagemtimes(Wy, pagemtimes(A, Wf));
        V_run(:, r) = reshape(sum(K .^ 2, [1 2]), T, 1);
        [U, ~, Vk] = pagesvd(K, 'econ');
        runs{r} = struct('A', A, 'G', G, 'Syy', Syy, 'w', pagemtimes(Wy, U(:, 1, :)), 'c', pagemtimes(Wf, Vk(:, 1, :)));
    end
    % fitted in run r, applied in run q
    rho_pair = nan(T, nb_runs, nb_runs);
    for r = 1:nb_runs
        w = runs{r}.w;
        c = runs{r}.c;
        for q = setdiff(1:nb_runs, r)
            num = pagemtimes(pagemtimes(w, 'transpose', runs{q}.A, 'none'), c);
            vy = pagemtimes(pagemtimes(w, 'transpose', runs{q}.Syy, 'none'), w);
            vf = pagemtimes(pagemtimes(c, 'transpose', runs{q}.G, 'none'), c);
            rho_pair(:, r, q) = reshape(num ./ sqrt(vy .* vf), T, 1);
        end
    end
    rho_x = mean(reshape(rho_pair(:, ~eye(nb_runs)), T, []), 2);
end

function W = inv_sqrt(S)
    [Vs, Ds] = eig((S + S') / 2);
    d = diag(Ds);
    W = Vs * diag(1 ./ sqrt(max(d, eps * max(d)))) * Vs';
end
