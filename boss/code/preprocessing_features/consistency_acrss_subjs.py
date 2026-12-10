# mean slider intensity of each participant, excerpt and slider (online ratings)
# input-dir: responses.tar.gz, audio_paths.csv, slider_labels_ita.csv
# output-dir: participant_song_slider_features.csv, and csv of the excluded traces and the missing files
import argparse
import json
import re
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd


def drop_short_traces(
    ts_by_user_song,
    min_missing_seconds=30.0,
):
    # drops the traces of a participant and song that end much earlier than the others of that song
    kept = {}
    excluded_rows = []

    songs = sorted({song for _, song in ts_by_user_song.keys()})

    # end time of each song
    max_duration_by_song = {}

    for song in songs:
        durations = [
            float(ts["time_s"].max())
            for (user_id, s), ts in ts_by_user_song.items()
            if (
                s == song
                and len(ts) > 1
                and np.isfinite(ts["time_s"].max())
            )
        ]

        if durations:
            # mean end time of the traces of the song
            max_duration_by_song[song] = np.mean(durations)

    # keep the traces that are close enough to it
    for (user_id, song), ts in ts_by_user_song.items():
        if song not in max_duration_by_song:
            excluded_rows.append(
                {
                    "user_id": user_id,
                    "song": song,
                    "duration_s": np.nan,
                    "song_max_duration_s": np.nan,
                    "missing_seconds_vs_song_max": np.nan,
                    "exclusion_reason": "no valid song duration available",
                }
            )
            continue

        if len(ts) <= 1 or not np.isfinite(ts["time_s"].max()):
            duration_s = np.nan
        else:
            duration_s = float(ts["time_s"].max())

        song_max_duration_s = max_duration_by_song[song]
        missing_seconds = song_max_duration_s - duration_s

        if not np.isfinite(duration_s) or missing_seconds > min_missing_seconds:
            excluded_rows.append(
                {
                    "user_id": user_id,
                    "song": song,
                    "duration_s": duration_s,
                    "song_max_duration_s": song_max_duration_s,
                    "missing_seconds_vs_song_max": missing_seconds,
                    "exclusion_reason": (
                        f"trace ends more than {min_missing_seconds} seconds "
                        "before the longest trace for this song"
                    ),
                }
            )
            continue

        kept[(user_id, song)] = ts

    excluded = pd.DataFrame(excluded_rows)
    return kept, excluded


def parse_audio_groups(responses_dir):
    # audio_group of each user that has exactly mvt1 ... mvt8
    rows = []

    for json_path in responses_dir.glob("user_*.json"):
        with json_path.open("r", encoding="utf-8") as f:
            data = json.load(f)

        session_data = data.get("session_data", {})
        user_id = session_data.get("user_id")
        audio_group = session_data.get("audio_group")

        if user_id is None or audio_group is None:
            continue

        csv_files = list(responses_dir.glob(f"user_{user_id}_mvt*.csv"))

        mvt_numbers = set()
        for csv_path in csv_files:
            m = re.search(r"_mvt(\d+)\.csv$", csv_path.name)
            if m:
                mvt_numbers.add(int(m.group(1)))

        if mvt_numbers == set(range(1, 9)):
            rows.append({
                "user_id": user_id,
                "audio_group": int(audio_group),
            })

    return (
        pd.DataFrame(rows)
        .drop_duplicates("user_id")
        .reset_index(drop=True)
    )


def load_audio_paths(path):
    audio = pd.read_csv(path)
    if "path" not in audio.columns:
        # one column without header
        audio = pd.read_csv(path, header=None, names=["path"])
    audio["audio_index"] = np.arange(len(audio))
    audio["song"] = audio["path"].map(lambda p: Path(str(p)).stem)
    return audio


def load_slider_labels(path):
    # one label per line
    labels = pd.read_csv(path, header=None).iloc[:, 0].astype(str).tolist()
    return [x.strip() for x in labels if x.strip()]


def extract_responses(archive_path, extract_dir):
    # unpack the archive and return the folder with the responses
    extract_dir.mkdir(parents=True, exist_ok=True)
    with tarfile.open(archive_path, mode="r:*") as tar:
        tar.extractall(extract_dir)
    responses_dir = extract_dir / "responses"
    if not responses_dir.exists():
        # files not nested
        responses_dir = extract_dir
    return responses_dir


def find_mvt_file(responses_dir, user_id, mvt_index):
    # the ids already start with user_, so the files are user_user_..._mvt1.csv
    pattern = f"*{user_id}_mvt{mvt_index}.csv"
    matches = sorted(responses_dir.glob(pattern))
    return matches[0] if matches else None


def read_mvt_csv(path, slider_labels):
    # first column is time in ms, then the sliders; a first row of 101s is a sentinel
    raw = pd.read_csv(path, header=None)
    expected_cols = 1 + len(slider_labels)
    if raw.shape[1] < expected_cols:
        raise ValueError(f"{path} has {raw.shape[1]} columns; expected at least {expected_cols}")

    raw = raw.iloc[:, :expected_cols].copy()
    raw.columns = ["time_ms"] + slider_labels

    slider_values = raw[slider_labels]
    raw = raw.loc[~(slider_values == 101).all(axis=1)].copy()

    # time in seconds from the first valid row
    raw["time_ms"] = pd.to_numeric(raw["time_ms"], errors="coerce")
    for lab in slider_labels:
        raw[lab] = pd.to_numeric(raw[lab], errors="coerce")
    raw = raw.dropna(subset=["time_ms"]).sort_values("time_ms")
    raw["time_s"] = (raw["time_ms"] - raw["time_ms"].iloc[0]) / 1000.0
    return raw[["time_s"] + slider_labels]


def slider_features(
    df,
    user_id,
    audio_group,
    mvt_index,
    song,
    path,
    slider_labels,
):
    duration = float(df["time_s"].max() - df["time_s"].min()) if len(df) else np.nan
    rows = []
    for slider in slider_labels:
        y = df[slider].to_numpy(dtype=float)
        rows.append(
            {
                "user_id": user_id,
                "audio_group": audio_group,
                "mvt_index": mvt_index,
                "song": song,
                "path": path,
                "slider": slider,
                "duration_s": duration,
                "n_samples": int(len(df)),
                "mean_intensity": float(np.nanmean(y)),
            }
        )
    return rows


def run(input_dir, output_dir):
    output_dir.mkdir(parents=True, exist_ok=True)
    archive = input_dir / "responses.tar.gz"
    audio_paths_file = input_dir / "audio_paths.csv"
    slider_labels_file = input_dir / "slider_labels_ita.csv"

    audio = load_audio_paths(audio_paths_file)
    slider_labels = load_slider_labels(slider_labels_file)
    responses_dir = extract_responses(archive, output_dir / "responses_extracted")
    groups = parse_audio_groups(responses_dir)

    # time series of each participant and song, filtered before the features
    feature_rows = []
    ts_by_user_song = {}
    meta_by_user_song = {}
    missing = []

    min_points = 30

    for _, row in groups.iterrows():
        user_id = row["user_id"]
        group = int(row["audio_group"])
        start = group * 8
        block = audio.iloc[start : start + 8].reset_index(drop=True)

        if len(block) != 8:
            missing.append(
                {
                    "user_id": user_id,
                    "problem": f"group {group} has fewer than 8 songs",
                }
            )
            continue

        for mvt_index in range(1, 9):
            song_row = block.iloc[mvt_index - 1]
            mvt_file = find_mvt_file(responses_dir, user_id, mvt_index)

            if mvt_file is None:
                missing.append(
                    {
                        "user_id": user_id,
                        "problem": f"missing mvt{mvt_index}",
                    }
                )
                continue

            ts = read_mvt_csv(mvt_file, slider_labels)

            song = str(song_row["song"])
            path = str(song_row["path"])
            key = (user_id, song)

            if len(ts) < min_points:
                missing.append(
                    {
                        "user_id": user_id,
                        "problem": (
                            f"mvt{mvt_index} ({song}) has only {len(ts)} valid time points, "
                            f"below the minimum of {min_points}"
                        ),
                    }
                )
                continue

            ts_by_user_song[key] = ts
            meta_by_user_song[key] = {
                "user_id": user_id,
                "audio_group": group,
                "mvt_index": mvt_index,
                "song": song,
                "path": path,
            }

    ts_by_user_song, excluded = drop_short_traces(
        ts_by_user_song,
        min_missing_seconds=30.0,
    )

    if not excluded.empty:
        excluded.to_csv(
            output_dir / "excluded_short_participant_song_traces.csv",
            index=False,
        )

    for key, ts in ts_by_user_song.items():
        meta = meta_by_user_song[key]

        feature_rows.extend(
            slider_features(
                ts,
                meta["user_id"],
                meta["audio_group"],
                meta["mvt_index"],
                meta["song"],
                meta["path"],
                slider_labels,
            )
        )

    features = pd.DataFrame(feature_rows)

    if features.empty:
        raise RuntimeError(
            "No valid participant-song traces remain after low-timepoint filtering. "
            f"Try lowering min_points below {min_points}."
        )

    features.to_csv(output_dir / "participant_song_slider_features.csv", index=False)

    if missing:
        pd.DataFrame(missing).to_csv(output_dir / "missing_files_or_mapping_issues.csv", index=False)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-dir", type=Path, default=Path("./"))
    parser.add_argument("--output-dir", type=Path, default=Path("slider_consistency_output"))
    args = parser.parse_args()
    run(args.input_dir, args.output_dir)


if __name__ == "__main__":
    main()
