# inter-rater reliability (ICC) of each slider, from participant_song_slider_features.csv
# song and participant are crossed random intercepts fit by REML, as the raters do not rate all the songs
# ICC(2,1) of a single rater and ICC(2,k) of the mean rating, k = harmonic mean of the raters per song
# python slider_dimension_reliability.py --features-csv slider_consistency_output/participant_song_slider_features.csv
import argparse
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from statsmodels.tools.sm_exceptions import ConvergenceWarning


def fit_variance_components(df):
    # rating ~ 1, returns (var_song, var_participant, var_residual) or None if the fit fails
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", category=ConvergenceWarning)
            model = smf.mixedlm(
                "mean_intensity ~ 1",
                data=df,
                groups=df["song"],
                re_formula="1",
                vc_formula={"participant": "0 + C(user_id)"},
            )
            result = model.fit(reml=True)

        var_song = float(result.cov_re.iloc[0, 0])
        var_participant = float(result.vcomp[0]) if len(result.vcomp) else 0.0
        var_residual = float(result.scale)
    except Exception:
        return None

    if not all(np.isfinite([var_song, var_participant, var_residual])):
        return None
    if var_song < 0 or var_participant < 0 or var_residual <= 0:
        return None
    return var_song, var_participant, var_residual


def icc_from_variances(var_song, var_participant, var_residual, k):
    # ICC(2,1) and ICC(2,k), song is the target and participant the rater
    denom_1 = var_song + var_participant + var_residual
    icc_1 = var_song / denom_1 if denom_1 > 0 else np.nan
    denom_k = var_song + (var_participant + var_residual) / k
    icc_k = var_song / denom_k if denom_k > 0 else np.nan
    return float(icc_1), float(icc_k)


def harmonic_mean_raters(df):
    counts = df.groupby("song")["user_id"].nunique().to_numpy(dtype=float)
    counts = counts[counts > 0]
    if len(counts) == 0:
        return np.nan
    return float(len(counts) / np.sum(1.0 / counts))


def bootstrap_icc_ci(
    df,
    k,
    n_boot,
    seed,
):
    # bootstrap over participants, returns the 95% limits of ICC(2,1) and ICC(2,k) and the number of fits that converged
    users = df["user_id"].unique()
    n_users = len(users)
    if n_users < 3:
        return np.nan, np.nan, np.nan, np.nan, 0

    rng = np.random.default_rng(seed)
    icc1_vals = []
    iccK_vals = []

    for _ in range(n_boot):
        draw = rng.integers(0, n_users, size=n_users)
        parts = []
        for draw_idx, u_idx in enumerate(draw):
            sub = df[df["user_id"] == users[u_idx]].copy()
            sub["user_id"] = f"{users[u_idx]}__{draw_idx}"
            parts.append(sub)
        resampled = pd.concat(parts, ignore_index=True)

        variances = fit_variance_components(resampled)
        if variances is None:
            continue
        icc1, iccK = icc_from_variances(*variances, k=k)
        if np.isfinite(icc1):
            icc1_vals.append(icc1)
        if np.isfinite(iccK):
            iccK_vals.append(iccK)

    n_converged = len(icc1_vals)
    if n_converged == 0:
        return np.nan, np.nan, np.nan, np.nan, 0

    icc1_vals = np.asarray(icc1_vals)
    iccK_vals = np.asarray(iccK_vals)
    return (
        float(np.percentile(icc1_vals, 2.5)),
        float(np.percentile(icc1_vals, 97.5)),
        float(np.percentile(iccK_vals, 2.5)) if len(iccK_vals) else np.nan,
        float(np.percentile(iccK_vals, 97.5)) if len(iccK_vals) else np.nan,
        n_converged,
    )


def run(features, n_boot, seed):
    rows = []
    slider_labels = list(dict.fromkeys(features["slider"]))  # first-appearance order

    for slider in slider_labels:
        sub = features[features["slider"] == slider][["user_id", "song", "mean_intensity"]].dropna()
        n_participants = sub["user_id"].nunique()
        n_songs = sub["song"].nunique()
        k = harmonic_mean_raters(sub)

        variances = fit_variance_components(sub)
        if variances is None:
            rows.append(
                {
                    "slider": slider,
                    "n_participants": n_participants,
                    "n_songs": n_songs,
                    "mean_raters_per_song": k,
                    "var_song": np.nan,
                    "var_participant": np.nan,
                    "var_residual": np.nan,
                    "icc2_1": np.nan,
                    "icc2_1_ci_low": np.nan,
                    "icc2_1_ci_high": np.nan,
                    "icc2_k": np.nan,
                    "icc2_k_ci_low": np.nan,
                    "icc2_k_ci_high": np.nan,
                    "n_boot_converged": 0,
                    "note": "model fit failed",
                }
            )
            print(f"  {slider}: model fit failed")
            continue

        var_song, var_participant, var_residual = variances
        icc1, iccK = icc_from_variances(var_song, var_participant, var_residual, k=k)

        icc1_lo, icc1_hi, iccK_lo, iccK_hi, n_conv = bootstrap_icc_ci(sub, k=k, n_boot=n_boot, seed=seed)

        rows.append(
            {
                "slider": slider,
                "n_participants": n_participants,
                "n_songs": n_songs,
                "mean_raters_per_song": k,
                "var_song": var_song,
                "var_participant": var_participant,
                "var_residual": var_residual,
                "icc2_1": icc1,
                "icc2_1_ci_low": icc1_lo,
                "icc2_1_ci_high": icc1_hi,
                "icc2_k": iccK,
                "icc2_k_ci_low": iccK_lo,
                "icc2_k_ci_high": iccK_hi,
                "n_boot_converged": n_conv,
                "note": "",
            }
        )
        print(f"  {slider}: ICC(2,1)={icc1:.3f} [{icc1_lo:.3f}, {icc1_hi:.3f}]  ICC(2,k={k:.1f})={iccK:.3f} [{iccK_lo:.3f}, {iccK_hi:.3f}]")

    return pd.DataFrame(rows)


def to_report(reliability):
    lines = []
    lines.append("# Per-dimension inter-rater reliability (online slider ratings)\n")
    lines.append(
        "Two-way random-effects ICC (McGraw & Wong ICC(2,.)), song and participant as "
        "crossed random intercepts fit by REML, to accommodate the block-randomized "
        "design in which each rater only rated a subset of songs.\n"
    )
    lines.append(
        "- `icc2_1`: single-rater reliability.\n"
        "- `icc2_k`: reliability of the mean rating across the online sample "
        "(k = harmonic mean raters/song), i.e. the reliability of the value that is "
        "actually used as the feature.\n"
        "- 95% CIs from a cluster bootstrap over raters (participants).\n"
    )
    cols = ["slider", "n_participants", "n_songs", "mean_raters_per_song", "icc2_1", "icc2_1_ci_low", "icc2_1_ci_high", "icc2_k", "icc2_k_ci_low", "icc2_k_ci_high"]
    lines.append(reliability[cols].round(3).sort_values("icc2_k", ascending=False).to_markdown(index=False))
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--features-csv", type=Path, required=True, help="participant_song_slider_features.csv")
    parser.add_argument("--output-dir", type=Path, default=Path("."))
    parser.add_argument("--n-boot", type=int, default=300)
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()

    args.output_dir.mkdir(parents=True, exist_ok=True)
    features = pd.read_csv(args.features_csv)

    print("Fitting per-dimension reliability models...")
    reliability = run(features, n_boot=args.n_boot, seed=args.seed)

    reliability.to_csv(args.output_dir / "slider_dimension_reliability.csv", index=False)
    (args.output_dir / "slider_dimension_reliability.md").write_text(to_report(reliability), encoding="utf-8")
    print(f"Wrote outputs to: {args.output_dir}")


if __name__ == "__main__":
    main()
