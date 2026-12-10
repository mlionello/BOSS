function x = zscore_inplace(x, block)
% zscore(x, 0, ndims(x)) by blocks of voxels, without the copy of x
% call as x = zscore_inplace(x) so matlab works in place
    if nargin < 2
        block = 4096;
    end
    sz = size(x);
    x = reshape(x, [], sz(end));
    for b = 1:block:size(x, 1)
        rows = b:min(b + block - 1, size(x, 1));
        x(rows, :) = zscore(x(rows, :), 0, 2);
    end
    x = reshape(x, sz);
end
