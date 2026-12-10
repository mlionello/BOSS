function output_folder = main(roi1_pattern, roi2_pattern, opts)

arguments
    roi1_pattern;
    roi2_pattern;
    opts.channel = ["left", "right"];
    opts.nb_perm_step1 = 0;
    opts.smooth_regions_padding = 0;
    opts.smooth_cortex_padding = 0;
    opts.numPermutations_individual = 0;
    opts.nb_perm = 0;
    opts.nb_signflip = 10000;
    opts.nb_permAVG = 0;
    opts.extra = 0;
    opts.winkler = 0;
    opts.checkpoint = [];
    opts.suffix_folder = [];
    opts.suffix_results = [];
    opts.cpus = 4;
    opts.target_model = "Searchlight_CanonCorr_pca2sphere";
    opts.radius = [1 2 3 4];
    opts.padding = [1 1 2 3];
    opts.pVxIn = 1;
    opts.feature_list = [];
    opts.update_params = 0;
    opts.setup_only = false;
end

    if ~opts.setup_only
        error("main only prepares the experiment folder: call it with 'setup_only', true. The analyses are run by run_npc_analysis");
    end

    addpath('../');
    constants();
    % Set up default options and validate inputs
    setupEnvironment(opts);
    opts.suffix_folder = getSuffix(opts.suffix_folder);
    opts.suffix_results = getSuffix(opts.suffix_results);

    % Initialize constants and check for existing checkpoint
    global commonmask_path;

    output_folder = initializeOutputFolder(opts);

    % Load or create masks and parameters
    [masks, params, downsampleRoi2, opts] = initializeMasksAndParams(roi1_pattern, roi2_pattern, opts, output_folder);

    % Load NIFTI info
    [info_nifti, paths_nifti, sublist] = loadNiftiInfo(output_folder);

    writeMasksNifti(output_folder, masks, info_nifti);

    % the per-subject fits read the common mask
    if ~exist(commonmask_path + ".mat", 'file')
        build_common_mask(paths_nifti, commonmask_path);
    end
end

% --- Helper function to set up the environment ---
function setupEnvironment(opts)
    global pkg_folder;

    addpath(fullfile(pkg_folder, 'code'));
    addpath(fullfile(pkg_folder, 'code', 'utils'), ...
        fullfile(pkg_folder, 'code', 'core/'), ...
        fullfile(pkg_folder, 'code', 'extra/'), ...
        fullfile(pkg_folder, 'code', 'preprocessing_features/'), ...
        fullfile(pkg_folder, 'code', 'searchlight/'));
    maxNumCompThreads(opts.cpus);
end
