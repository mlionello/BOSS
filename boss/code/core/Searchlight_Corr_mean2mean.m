classdef Searchlight_Corr_mean2mean < CanonCorr_Base
    properties
        targetPropInVx
        targetRoiTemplate
        analyser
        mdata
        targetRadius
        targetPadding
        saveactivity
        featOnTarget
        img_size

        center_indices
    end
    methods
        function obj = Searchlight_Corr_mean2mean(opts)
            arguments
                opts (1, 1) struct
            end
            obj = obj@CanonCorr_Base(opts);
            fields = {'targetRadius', 'targetPadding', 'targetPropInVx', ...
                'saveactivity'};
            init = struct('targetRadius', [1 2 3 4], 'targetPadding', [1 1 2 3], ...
                'targetPropInVx', 1, ...
                'saveactivity', 0, 'featOnTarget', [], 'analyser', @perform_full_and_res_corr_on_searchlight.corr);
            obj = parse_args(obj, fields, init, opts);

            obj.img_size = size(obj.targetRegionMask);

            for k = 1:numel(obj.targetRadius)
                obj.targetRoiTemplate{k} = create_template(obj.img_size, ...
                    obj.targetRadius(k), obj.targetPadding(k));
            end

            obj.mdata = struct('targetRegionMask', obj.targetRegionMask, ...
                'nb_perm', obj.nb_perm, ...
                'extra', obj.extra);
            obj.mdata.feature_regressors = obj.feature_regressors;
            obj.mdata.sourceRegionMask = obj.sourceRegionMask;
            obj.center_indices = cell(numel(obj.targetRadius), 2);
            obj.featOnTarget = cell(numel(obj.targetRadius), 2);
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

                target_mask = obj.targetRegionMask;
                target_mask(indices_source) = 0;

                for radius = opts.radius
                    template_index = find(obj.targetRadius == radius, 1);

                    % Construct file paths using file_out_id and index
                    center_indices_file = fullfile(opts.out_dir, sprintf('center_indices_ch_%s_rad_%d.mat', channel, radius));

                    if ~exist(center_indices_file, 'file')
                        mdata_only_one_channel = obj.mdata;
                        mdata_only_one_channel.feature_regressors = cellfun(@(x) x(:, :, ch_indx), mdata_only_one_channel.feature_regressors, 'UniformOutput', false);

                        [~, center_indices] = searchlight(sourceRegion2D, obj.targetPropInVx, ...
                            target_mask, targetRoi2D, ...
                            obj.targetRoiTemplate{template_index}, [], mdata_only_one_channel, ...
                            obj.sourceRegionMask{region_index}); % for template in templates (radius range)

                        % Save results to file
                        save(center_indices_file, 'center_indices', '-v7.3');
                    end

                    % Store file paths
                    if isempty(obj.center_indices{template_index, ch_indx})
                        obj.center_indices{template_index, ch_indx} = center_indices_file; end
                end
            end
        end
    end

end