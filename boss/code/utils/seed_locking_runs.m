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
        % at each lag: Pillai trace of the whitened cross products and their first canonical pair
        w = zeros(m, T);
        c = zeros(k, T);
        for t = 1:T
            Wf = inv_sqrt(G(:, :, t));
            K = Wy * A(:, :, t) * Wf;
            V_run(t, r) = sum(K(:) .^ 2);
            [U, ~, Vk] = svd(K, 'econ');
            w(:, t) = Wy * U(:, 1);
            c(:, t) = Wf * Vk(:, 1);
        end
        runs{r} = struct('A', A, 'G', G, 'Syy', Syy, 'w', w, 'c', c);
    end
    % fitted in run r, applied in run q
    rho_pair = nan(T, nb_runs, nb_runs);
    for r = 1:nb_runs
        for q = setdiff(1:nb_runs, r)
            for t = 1:T
                w = runs{r}.w(:, t);
                c = runs{r}.c(:, t);
                num = w' * runs{q}.A(:, :, t) * c;
                vy = w' * runs{q}.Syy * w;
                vf = c' * runs{q}.G(:, :, t) * c;
                rho_pair(t, r, q) = num / sqrt(vy * vf);
            end
        end
    end
    rho_x = mean(reshape(rho_pair(:, ~eye(nb_runs)), T, []), 2);
end

function W = inv_sqrt(S)
    [Vs, Ds] = eig((S + S') / 2);
    d = diag(Ds);
    W = Vs * diag(1 ./ sqrt(max(d, eps * max(d)))) * Vs';
end
