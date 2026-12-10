function atlas = repl_atlas(atlas_dir, nmm_file)
% HCPex parcels and Neuromorphometrics labels on the 2 mm grid of the results (96 x 114 x 96), with the
% group of every parcel used in the tables
    grid_size = [96 114 96];
    affine = [2 0 0 -96; 0 2 0 -132; 0 0 2 -78; 0 0 0 1];  % voxel indices counted from 0 -> mm

    hcpex = round(double(niftiread(fullfile(atlas_dir, 'HCPex_resampled.nii.gz'))));
    if ~isequal(size(hcpex), grid_size)
        error("HCPex_resampled.nii.gz is %s, the results grid is %s.", mat2str(size(hcpex)), mat2str(grid_size));
    end
    names = containers.Map('KeyType', 'double', 'ValueType', 'char');
    for line = string(splitlines(fileread(fullfile(atlas_dir, 'labels_HCPex.txt'))))'
        parts = split(strtrim(line));
        if numel(parts) >= 2 && ~isnan(str2double(parts(1)))
            names(str2double(parts(1))) = char(parts(2));
        end
    end

    % voxel centres in mm, and the hemisphere check: left parcels lie at negative x
    [i, j, k] = ndgrid(0:grid_size(1) - 1, 0:grid_size(2) - 1, 0:grid_size(3) - 1);
    xyz = [affine(1, 1) * i(:) + affine(1, 4), affine(2, 2) * j(:) + affine(2, 4), affine(3, 3) * k(:) + affine(3, 4)];
    ids = cell2mat(keys(names));
    is_left = cellfun(@(id) startsWith(names(id), 'L_'), num2cell(ids));
    is_right = cellfun(@(id) startsWith(names(id), 'R_'), num2cell(ids));
    in_left = ismember(hcpex(:), ids(is_left));
    in_right = ismember(hcpex(:), ids(is_right));
    if ~(mean(xyz(in_left, 1)) < -10 && mean(xyz(in_right, 1)) > 10)
        error("the hemispheres of HCPex_resampled.nii.gz are not those of the results grid.");
    end

    % Neuromorphometrics (SPM12) on the grid, nearest neighbour
    V = spm_vol(char(nmm_file));
    nmm_volume = spm_read_vols(V);
    voxel = V.mat \ [xyz, ones(size(xyz, 1), 1)]';
    voxel = rint(voxel(1:3, :))';
    inside = all(voxel >= 1 & voxel <= V.dim, 2);
    nmm = zeros(prod(grid_size), 1);
    nmm(inside) = round(nmm_volume(sub2ind(V.dim, voxel(inside, 1), voxel(inside, 2), voxel(inside, 3))));

    [dist, near] = bwdist(hcpex > 0);

    atlas.grid_size = grid_size;
    atlas.affine = affine;
    atlas.hcpex = hcpex;
    atlas.names = names;
    atlas.nmm = reshape(nmm, grid_size);
    atlas.dist = dist;
    atlas.near = near;
    atlas.cerebellum = [38 39 40 41 71 72 73];
    atlas.brainstem = 35;
    [atlas.section_of, atlas.subcortical_of] = groups();
end

function x = rint(x)
% round half to even
    r = round(x);
    tie = abs(x - fix(x)) == 0.5;
    r(tie) = 2 * round(x(tie) / 2);
    x = r;
end

function [section_of, subcortical_of] = groups()
    sections = {
        'V1', 'V1'
        'V2-V4', 'V2 V3 V4'
        'Dorsal visual', 'V3A V3B V6 V6A V7 IPS1'
        'Ventral visual', 'V8 VVC PIT FFC VMV1 VMV2 VMV3'
        'MT+', 'V3CD LO1 LO2 LO3 V4t FST MT MST PH'
        'Somatomotor', '4 3a 3b 1 2'
        'Paracentral/MCC', '24dd 24dv 6mp 6ma SCEF 5m 5L 5mv'
        'Premotor', '55b 6d 6a FEF 6v 6r PEF'
        'Post. opercular', '43 FOP1 OP4 OP1 OP2-3 PFcm'
        'Early auditory', 'A1 LBelt MBelt PBelt RI'
        'Auditory assoc.', 'A4 A5 STSdp STSda STSvp STSva STGa TA2'
        'Insula/front. operc.', '52 PI Ig PoI1 PoI2 FOP2 FOP3 MI AVI AAIC Pir FOP4 FOP5'
        'Medial temporal', 'H Hipp PreS EC PeEc PHA1 PHA2 PHA3'
        'Lateral temporal', 'PHT TE1p TE1m TE1a TE2p TE2a TGv TGd TF'
        'TPOJ', 'TPOJ1 TPOJ2 TPOJ3 STV PSL'
        'Sup. parietal', 'LIPv LIPd VIP AIP MIP 7PC 7AL 7Am 7PL 7Pm'
        'Inf. parietal', 'PGp PGs PGi PFm PF PFt PFop IP0 IP1 IP2'
        'PCC/precuneus', 'DVT ProS POS1 POS2 RSC v23ab d23ab 31pv 31pd 31a 23d 23c PCV 7m'
        'ACC/mPFC', '33pr p24pr a24pr p24 a24 p32pr a32pr d32 p32 s32 8BM 9m 10v 10r 25'
        'OFC/polar frontal', '47s 47m a47r 11l 13l a10p p10p 10pp 10d OFC pOFC'
        'Inf. frontal', '44 45 IFJp IFJa IFSp IFSa 47l p47r'
        'DLPFC', '8C 8Av i6-8 s6-8 SFL 8BL 9p 9a 8Ad p9-46v a9-46v 46 9-46d'
        };
    section_of = containers.Map('KeyType', 'char', 'ValueType', 'char');
    for r = 1:size(sections, 1)
        for parcel = strsplit(sections{r, 2}, ' ')
            section_of(parcel{1}) = sections{r, 1};
        end
    end
    subcortical = {
        'Thalamus', 'AV CeM CL CM LD LGN LP L-Sg MDl MDm MGN MV(Re) Pf PuA PuI PuL PuM VA VLa VLp VPL'
        'Basal ganglia', 'Putam Caud NAc Gpe Gpi'
        'Amygdala', 'Amyg'
        'Midbrain', 'SNpc SNpr VTA MB'
        'Basal forebrain', 'Septum Nb'
        };
    subcortical_of = containers.Map('KeyType', 'char', 'ValueType', 'char');
    for r = 1:size(subcortical, 1)
        for parcel = strsplit(subcortical{r, 2}, ' ')
            subcortical_of(parcel{1}) = subcortical{r, 1};
        end
    end
end
