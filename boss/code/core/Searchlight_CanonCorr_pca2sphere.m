classdef Searchlight_CanonCorr_pca2sphere < CanonCorr_Base
    properties
        targetPropInVx
        targetRoiTemplate
        analyserapply
        analyserfit
        mdata
        targetRadius
        targetPadding
        saveactivity
        featOnTarget
        img_size

        center_indices
        pca_source
    end
    methods
        function obj = Searchlight_CanonCorr_pca2sphere(opts)
            arguments
                opts (1, 1) struct
            end
            obj = obj@CanonCorr_Base(opts);
            fields = {'targetRadius', 'targetPadding', 'targetPropInVx', ...
                'analyserapply', 'analyserfit', 'saveactivity'};
            init = struct('targetRadius', [1 2 3 4], 'targetPadding', [1 1 2 3], ...
                'targetPropInVx', 1, 'analyserfit', @perform_cca_on_searchlight.fit, ...
                'analyserapply', @perform_cca_on_searchlight.apply, ...
                'saveactivity', 0, 'featOnTarget', []);
            obj = parse_args(obj, fields, init, opts);

            %assert(isscalar(unique(cellfun(@(x) size(x), obj.targetRegionMask))));
            %obj.img_size = size(obj.targetRegionMask{1});
            obj.img_size = size(obj.targetRegionMask);

            for k = 1:numel(obj.targetRadius)
                obj.targetRoiTemplate{k} = create_template(obj.img_size, ...
                    obj.targetRadius(k), obj.targetPadding(k));
            end

            obj.mdata = struct('targetRegionMask', obj.targetRegionMask, ...
                'winkler', obj.winkler, ...
                'nb_perm', obj.nb_perm, ...
                'extra', obj.extra);
            obj.mdata.feature_regressors = obj.feature_regressors;
            obj.mdata.sourceRegionMask = obj.sourceRegionMask;
            obj.coeff = cell(numel(obj.targetRadius), 2);
            obj.center_indices = cell(numel(obj.targetRadius), 2);
            obj.featOnTarget = cell(numel(obj.targetRadius), 2);
            obj.pca_source = cell(numel(obj.targetRadius), 2);
        end

        function obj = update_params(obj, params)
            if params.changed_features
                obj.feature_regressors = params.feature_regressors;
                obj.mdata.feature_regressors = params.feature_regressors;
                obj.feature_names = params.feature_names;
            end
            if ~isequal(params.targetRadius, obj.targetRadius) || ~isequal(params.targetPadding, obj.targetPadding)
                for i = 1:length(params.targetRadius)
                    rad_i = params.targetRadius(i);
                    padd_i = params.targetPadding(i);

                    indx = find(obj.targetRadius == rad_i);
                    if ~any(padd_i == obj.targetPadding(indx))
                        error("radius/padding pair subsampling not found in training parameters");
                    end
                end
            end
        end

        function obj = fit(obj, nifti_image_avg, opts)
            arguments
                obj;
                nifti_image_avg;
                opts.channel = ["left", "right"];
                opts.radius = obj.targetRadius;
                opts.out_dir = "./";
            end

            % same for both channels, built once to save memory
            targetRoi = nifti_image_avg .* obj.targetRegionMask; % ALL BRAIN
            targetRoi2D = reshape(targetRoi, [], size(targetRoi, 4));

            for channel = opts.channel
                switch channel
                    case "right"
                        region_index = 1; % source on left emisphere
                        ch_indx = 2; % right channel
                    case "left"
                        region_index = 2; % source on right emisphere
                        ch_indx = 1; % left channel
                end

                indices_source = find(obj.sourceRegionMask{region_index});
                sourceRegion2D = extract2DRois(indices_source, nifti_image_avg);
                pca_source_mu = mean(sourceRegion2D, 1);
                pca_source_sigma = std(sourceRegion2D, 0, 1);
                sourceRegion2D_z = (sourceRegion2D - pca_source_mu) ./ pca_source_sigma;

                target_mask = obj.targetRegionMask;
                target_mask(indices_source) = 0;

                for radius = opts.radius
                    template_index = find(obj.targetRadius == radius, 1);

                    [pca_on_source{template_index, ch_indx}, source_pca_score] = pca(sourceRegion2D_z, "NumComponents", min(obj.targetRoiTemplate{template_index}.maxnbvx, size(sourceRegion2D_z,2)));
                    pca_source_mu_ch{template_index, ch_indx} = pca_source_mu;
                    pca_source_sigma_ch{template_index, ch_indx} = pca_source_sigma;

                    % Construct file paths using file_out_id and index
                    coeff_file = fullfile(opts.out_dir, sprintf('coeff_ch_%s_rad_%d.mat', channel, radius));
                    center_indices_file = fullfile(opts.out_dir, sprintf('center_indices_ch_%s_rad_%d.mat', channel, radius));
                    pca_source_file = fullfile(opts.out_dir, sprintf('pca_on_source_ch_%s_rad_%d.mat', channel, radius));

                    if ~exist(coeff_file, 'file')
                        mdata_only_one_channel = obj.mdata;
                        mdata_only_one_channel.feature_regressors = cellfun(@(x) x(:, :, ch_indx), mdata_only_one_channel.feature_regressors, 'UniformOutput', false);

                        [coeff, center_indices] = searchlight(source_pca_score, obj.targetPropInVx, ...
                            target_mask, targetRoi2D, ...
                            obj.targetRoiTemplate{template_index}, obj.analyserfit, mdata_only_one_channel, ...
                            obj.sourceRegionMask{region_index}); % for template in templates (radius range)

                        % Save results to file
                        save(coeff_file, 'coeff');
                        save(center_indices_file, 'center_indices');
                        save(pca_source_file, 'pca_on_source', 'pca_source_mu_ch', 'pca_source_sigma_ch')
                    end

                    % Store file paths
                    if isempty(obj.coeff{template_index, ch_indx})
                        obj.coeff{template_index, ch_indx} = coeff_file; end
                    if isempty(obj.center_indices{template_index, ch_indx})
                        obj.center_indices{template_index, ch_indx} = center_indices_file; end
                    if isempty(obj.pca_source{template_index, ch_indx})
                        obj.pca_source{template_index, ch_indx} = pca_source_file; end
                end
            end
        end
    end

end