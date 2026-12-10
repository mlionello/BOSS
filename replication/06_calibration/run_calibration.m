function status = run_calibration()
% 06_calibration: calibration of the npc test on the participants' empirical nulls (Results 3.4): every retained shift
% in turn is taken as the real alignment of all participants, and the Fisher combination is tested against the
% other shifts; false-positive rate of the group test at alpha .05 and .01 and of the participant-level u-values
% REPL_SOURCE=reference uses the nulls stored in the reference results folder, nothing is recomputed
    cfg = repl_config();
    ws = repl_workspace(cfg);
    out_dir = fullfile(cfg.out_dir, '06_calibration');
    chk = repl_checks("06_calibration", out_dir);
    published = readtable(fullfile(cfg.reference_dir, 'families.csv'), 'TextType', 'string');

    if cfg.source == "reference"
        results_root = cfg.reference.results_root;
        seeds = cfg.seed;
        pattern = sprintf(cfg.reference.results_pattern, "%s", cfg.target_model);
        if strlength(results_root) == 0
            error("set reference.results_root in replication/config.local.json for the reference nulls.");
        end
    else
        repl_need(ws, ["derivatives", "spm12"], "06_calibration");
        folder = repl_results_folder(cfg, ws, "workspace");
        for fam = cfg.families
            rng(0);
            validate_null_shape(folder, cfg.radius, cfg.channel, fam, 'n_subjects_sample', cfg.calibration_subjects, ...
                'n_centers_sample', cfg.calibration_centers);
        end
        results_root = ws.res_dir;
        seeds = cfg.seed_name;
        pattern = "*__%s_WSCV_" + cfg.target_model;
    end

    T = calib_exhaustive(results_root, out_dir, 'seeds', seeds, 'families', cfg.families, 'folder_pattern', pattern, ...
        'radius', cfg.radius, 'channel', cfg.channel);

    for fam = cfg.families
        row = T(T.family == fam, :);
        tag = fam + ": ";
        pub = published(published.family == fam, :);
        chk.equal(tag + "participants", row.n_subj, ternary(cfg.source == "reference", 25, cfg.calibration_subjects));
        chk.equal(tag + "smallest shift (TR)", row.min_shift, pub.min_shift);
        chk.equal(tag + "shifts taken as the real alignment", row.n_shifts, pub.n_null);
        chk.info(tag + "centres sampled", row.n_centres);
        if ~cfg.quick && cfg.source == "workspace"
            chk.within(tag + "centres sampled (published: 198)", row.n_centres, 190, 200);
        end
        chk.info(tag + "FWER at .05, 95% interval", [row.fwer05, row.fwer05_lo, row.fwer05_hi]);
        chk.info(tag + "FWER at .01, 95% interval", [row.fwer01, row.fwer01_lo, row.fwer01_hi]);
        chk.info(tag + "participant-level u below .05 / .01 / .001", [row.u05, row.u01, row.u001]);
        chk.holds(tag + "nominal .05 inside the interval of the FWER", row.fwer05_lo <= 0.05 && 0.05 <= row.fwer05_hi);
        chk.holds(tag + "nominal .01 inside the interval of the FWER", row.fwer01_lo <= 0.01 && 0.01 <= row.fwer01_hi);

        % published: FWER 0.051-0.054 (confidence limits 0.027-0.089) and 0.010-0.012; u below .05 / .01 / .001 in
        % 5.5-6.0% / 2.3-3.0% / 0.9-1.4% of the cases. Other centres give another sample of the same nulls, so the
        % interval of this run has to reach the published range, and the reference nulls have to fall in it.
        ranges = {"FWER at .05", row.fwer05, row.fwer05_lo, row.fwer05_hi, 0.051, 0.054
            "FWER at .01", row.fwer01, row.fwer01_lo, row.fwer01_hi, 0.010, 0.012
            "u below .05", row.u05, row.u05_lo, row.u05_hi, 0.055, 0.060
            "u below .01", row.u01, row.u01_lo, row.u01_hi, 0.023, 0.030
            "u below .001", row.u001, row.u001_lo, row.u001_hi, 0.009, 0.014};
        for r = 1:size(ranges, 1)
            [name, value, lo, hi, pub_lo, pub_hi] = ranges{r, :};
            if cfg.source == "reference"
                chk.within(tag + name + " (published " + sprintf("%g-%g", pub_lo, pub_hi) + ")", value, pub_lo - 5e-4, pub_hi + 5e-4);
            else
                chk.holds(tag + name + ": interval reaches the published range " + sprintf("%g-%g", pub_lo, pub_hi), ...
                    lo <= pub_hi && hi >= pub_lo);
            end
        end
    end
    status = chk.finish();
end

function out = ternary(condition, a, b)
    if condition
        out = a;
    else
        out = b;
    end
end
