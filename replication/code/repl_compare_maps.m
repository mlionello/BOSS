function repl_compare_maps(chk, cfg, mine_dir, ref_dir, label)
% voxel-by-voxel comparison of the Result_*.nii.gz maps of one group test folder with the reference's
% (statistic, 1 - p_FWE and the maps above each FWE threshold); a map written by only one of the two fails
    if ~isfolder(ref_dir)
        chk.skip(label + ": maps vs reference", "no folder " + ref_dir);
        return
    end
    mine = map_files(mine_dir);
    ref = map_files(ref_dir);
    names = union(string(mine.keys), string(ref.keys));
    if isempty(names)
        chk.skip(label + ": maps vs reference", "no Result_*.nii.gz map in either folder");
        return
    end
    for name = names(:)'
        tag = label + ": map " + name;
        if ~isKey(mine, name) || ~isKey(ref, name)
            where = "only in the reference";
            if isKey(mine, name)
                where = "only here";
            end
            chk.holds(tag + " written by both", false, where);
            continue
        end
        a = niftiinfo(mine(name));
        b = niftiinfo(ref(name));
        chk.close(tag + ": voxel size and transform", [a.PixelDimensions(1:3), a.Transform.T(:)'], ...
            [b.PixelDimensions(1:3), b.Transform.T(:)'], 'abs', 1e-6);
        x = double(niftiread(a));
        y = double(niftiread(b));
        if ~isequal(size(x), size(y))
            chk.holds(tag + ": voxels vs reference", false, "sizes differ " + mat2str(size(x)) + " vs " + mat2str(size(y)));
            continue
        end
        % the same tolerance as the statistic of every centre in 03_group_tests
        allowed = 1e-3 + cfg.tol.statistic_rel * abs(y);
        n_diff = nnz(abs(x - y) > allowed);
        n_support = nnz(xor(x ~= 0, y ~= 0));
        chk.holds(tag + ": voxels vs reference", n_diff == 0, sprintf("%d of %d voxels differ (largest difference %.3g), " + ...
            "%d nonzero in only one of the two", n_diff, numel(y), max(abs(x(:) - y(:))), n_support));
    end
end

function files = map_files(folder)
% base name -> file; niftiwrite of older releases wrote .nii.nii.gz
    files = containers.Map('KeyType', 'char', 'ValueType', 'char');
    for f = dir(fullfile(folder, "Result_*.nii*"))'
        base = regexprep(f.name, '(\.nii)+(\.gz)?$', '');
        files(base) = fullfile(f.folder, f.name);
    end
end
