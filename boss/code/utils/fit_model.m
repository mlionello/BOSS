function model = fit_model(average_subj_data, output_folder, target_model, init_model, opts)
    % average_subj_data is the path (no extension) of the saved image, or the image itself
    from_disk = isstring(average_subj_data) || ischar(average_subj_data);
    if from_disk
        average_subj_path = average_subj_data + ".mat";
        fprintf(" using average subject from:\n\t%s\n", average_subj_path);
    else
        fprintf(" using average subject from memory\n");
        nifti_image_avg = average_subj_data;
    end

    %%% Model fitting on average subject
    if ~exist(fullfile(output_folder, 'model.mat'), 'file')
        if isfield(opts, 'update_features') && opts.update_features
            error("there is no model, but an update of feature list is required\n");
        end
        model = eval([target_model + "(init_model)"]);

        fprintf("Analysing (fitting) average subject:\n");
        if from_disk
            msg = compose("\tloading avg image...");
            fprintf(msg);
            load(average_subj_path, 'nifti_image_avg');
            fprintf('Done\n');
        end
        model = model.fit(nifti_image_avg, 'out_dir', output_folder);

        fprintf('saving model...')
        save(fullfile(output_folder, 'model'), "model", '-v7.3');
        fprintf('Done\n');
    else
        fprintf("\tLoading fitted model... ");
        load(fullfile(output_folder, 'model.mat'), 'model');
        fprintf("Done\n");
        if opts.update_params
            model = model.update_params(init_model);
        end
    end
end
