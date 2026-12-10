function [V, R2_reg] = seed_locking_lags(P, F)
% seed signal P [T x m] explained by the family F [T x k] at every circular lag
% V(s+1): Pillai trace at lag s (s = 0 is the real alignment)
% R2_reg(s+1, a): R2 of regressor a alone
arguments
    P (:,:) double
    F (:,:) double
end
    T = size(P, 1);
    if size(F, 1) ~= T
        error("P has %d time points, F %d.", T, size(F, 1));
    end
    Pc = P - mean(P, 1);
    % orthonormal basis of the span of the seed signal
    [U, S, ~] = svd(Pc, 'econ');
    sv = diag(S);
    Q = U(:, sv > max(sv) * 1e-10);
    Fc = F - mean(F, 1);
    [R, not_pd] = chol(Fc' * Fc);
    if not_pd ~= 0
        error("the family is rank-deficient after demeaning.");
    end
    % whitened family
    Fw = Fc / R;
    Qhat = fft(Q);
    V = zeros(T, 1);
    for a = 1:size(Fw, 2)
        M = ifft(Qhat .* conj(fft(Fw(:, a))), [], 1, 'symmetric');
        V = V + sum(M .^ 2, 2);
    end
    if nargout > 1
        Fn = Fc ./ vecnorm(Fc);
        R2_reg = zeros(T, size(F, 2));
        for a = 1:size(F, 2)
            M = ifft(Qhat .* conj(fft(Fn(:, a))), [], 1, 'symmetric');
            R2_reg(:, a) = sum(M .^ 2, 2);
        end
    end
end
