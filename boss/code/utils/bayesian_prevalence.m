function [gamma_map, hpdi, nb_sig] = bayesian_prevalence(p, alpha, beta, level)
% prevalence of an effect from one p-value per subject (Ince et al. 2021)
% beta: sensitivity of the within-subject test
arguments
    p (:,1) double
    alpha (1,1) double {mustBeInRange(alpha, 0, 1, "exclusive")} = 0.05
    beta (1,1) double {mustBeInRange(beta, 0, 1, "exclude-lower")} = 1
    level (1,1) double {mustBeInRange(level, 0, 1, "exclusive")} = 0.95
end
    p = p(~isnan(p));
    n = numel(p);
    nb_sig = nnz(p < alpha);
    gamma_map = min(max((nb_sig / n - alpha) / (beta - alpha), 0), 1);
    g = linspace(0, 1, 10001)';
    % posterior of the prevalence on a grid, uniform prior
    theta = alpha + (beta - alpha) * g;
    logpost = nb_sig * log(theta) + (n - nb_sig) * log1p(-min(theta, 1 - eps));
    post = exp(logpost - max(logpost));
    post = post / sum(post);
    [~, order] = sort(post, 'descend');
    inside = false(size(g));
    inside(order(1:find(cumsum(post(order)) >= level, 1))) = true;
    hpdi = [min(g(inside)), max(g(inside))];
end
