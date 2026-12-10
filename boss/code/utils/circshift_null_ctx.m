function ctx = circshift_null_ctx(source_stats, target_stats, opts)
% per chunk of centers, shared by all the features: series, ffts, corr_full
% source_stats can be one column shared by all the centers (mean2mean)
arguments
    source_stats (:,:) single
    target_stats (:,:) single
    opts.fft (1,1) logical = true  % false skips Uhat and Vhat
end

    shared_source = size(source_stats, 2) == 1 && size(target_stats, 2) ~= 1;
    assert(shared_source || isequal(size(source_stats), size(target_stats)), ...
        "source_stats must have one column per center or a single shared column (got %s vs %s).", ...
        mat2str(size(source_stats)), mat2str(size(target_stats)));

    Uc = double(source_stats) - mean(double(source_stats), 1);
    Vc = double(target_stats) - mean(double(target_stats), 1);

    ctx = struct();
    ctx.T = size(source_stats, 1);
    ctx.nb_centers = size(target_stats, 2);
    ctx.shared_source = shared_source;
    ctx.Uc = Uc;
    ctx.Vc = Vc;
    ctx.UcUc = sum(Uc.^2, 1);
    ctx.VcVc = sum(Vc.^2, 1);
    ctx.UcVc = sum(Uc .* Vc, 1);
    ctx.corr_full = fast_corr(single(Uc), single(Vc));
    if opts.fft
        ctx.Uhat = fft(Uc, [], 1);
        ctx.Vhat = fft(Vc, [], 1);
    end
end
