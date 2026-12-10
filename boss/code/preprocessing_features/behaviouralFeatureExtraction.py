import os
import pandas as pd
import json
import numpy as np
from scipy.io import savemat


def load_audio_paths(audio_paths_file):
    """Load audio paths and split into batches of 8."""
    audio_df = pd.read_csv(audio_paths_file)
    audio_batches = [audio_df['path'][i:i + 8].tolist() for i in range(0, len(audio_df), 8)]
    return audio_batches


def get_audio_group(user_json_file):
    """Get audio group from the user's JSON file."""
    with open(user_json_file, 'r', encoding='utf-8') as f:
        user_data = json.load(f)
    return int(user_data['session_data']['audio_group'])


def load_and_plot_time_series(list_audio_files, folder_path, labels_path, audio_paths_file, onset_times, duration_times):
    """
    Loads each 'user_*_mvt{1..8}.csv' file from the folder, uses labels from labels.csv,
    and generates separate comparison plots for each column across users for each movement.

    Parameters:
        folder_path (str): Path to the folder containing CSV files.
        labels_path (str): Path to the CSV file containing column labels.
    """
    # Step 1: Load column labels
    column_labels = [
        "Meraviglia", "Gioia/Felicità", "Dolcezza/Tenerezza", "Melanconia", "Tristezza",
        "Tranquillità/Quiete", "Potenza/Energico", "Tensione", "Rabbia", "Paura"
    ]

    # Load audio paths in batches based on group
    audio_batches = load_audio_paths(audio_paths_file)
    song_names = np.unique([b for a in audio_batches for b in a]).tolist()

    # Initialize a dictionary to hold data by movement and by column within each movement
    data_by_movement = {f'{label}': {song: [] for song in song_names} for label in column_labels}

    # Define a common timeline (max length based on onset times across all files)
    common_timeline = [np.linspace(0, dur, num=dur*10) for dur in duration_times]

    ok_users = {os.path.splitext(f)[0].replace('_mvt8', '') for f in os.listdir(folder_path) if f.endswith('_mvt8.csv')}

    # Step 2: Iterate through CSV files and load data
    for filename in os.listdir(folder_path):
        file_stem = os.path.splitext(filename)[0]
        current_user = "_".join(file_stem.split('_')[:-1])
        if current_user not in ok_users:
            continue

        user_json_file = os.path.join(folder_path, current_user + ".json")
        audio_group = get_audio_group(user_json_file)

        song_titles = audio_batches[audio_group]

        if filename.startswith("user_") and filename.endswith(".csv") and "_mvt" in filename:
            # Identify the movement number
            movement = filename.split('_mvt')[1].split('.csv')[0]

            file_path = os.path.join(folder_path, filename)
            current_track = song_titles[int(movement)-1]

            try:
                df = pd.read_csv(file_path)
                onset_time = df.iloc[:, 0]  # First column for onset times
                data = df.iloc[:, 1:]  # The remaining columns are the data
                data.columns = column_labels

                # Interpolate data to fit the common timeline
                for label in column_labels:
                    onset_index = [j for j, a in enumerate(list_audio_files) if a in current_track]
                    onset_index = onset_index[0]
                    interpolated_data = np.interp(common_timeline[onset_index], onset_time*0.001, data[label])

                    data_by_movement[label][current_track].append((filename, interpolated_data))

            except Exception as e:
                print(f"Error reading {file_path}: {e}")

    max_num_timepoints = np.max([len(time_points) for time_points in common_timeline])
    behavFeatDict = {}
    behavFeatDict_subj = np.zeros([len(column_labels), len(ok_users), len(song_names)*2, max_num_timepoints])*np.nan
    tracks_processed = []
    for j, stimuli_i in enumerate(list_audio_files):
        # if stimuli_i in tracks_processed:
        #     prev_pos = tracks_processed.index(stimuli_i)
        #     for key, value in behavFeatDict.items():
        #         behavFeatDict_tmp = value[prev_pos]
        #         behavFeatDict[key].append([behavFeatDict_tmp])
        #     behavFeatDict_subj[k, indx_user[0], j, :len(user_data)] = user_data
        #
        # else:
            for k, feature in enumerate(column_labels):
                current_key = [b for b in song_names if stimuli_i in b]
                current_key = current_key[0]
                columns_data = data_by_movement[feature][current_key]
                all_user_data = []
                for user_file, user_data in columns_data:
                    indx_user = [user_i for user_i, user in enumerate(ok_users) if user in user_file]
                    behavFeatDict_subj[k, indx_user[0], j, :len(user_data)] = user_data
                    all_user_data.append(user_data)
                if feature not in behavFeatDict:
                    behavFeatDict[feature] = [np.mean(all_user_data, axis=0).tolist()]
                    behavFeatDict[f"{feature}_std"] = [np.std(all_user_data, axis=0).tolist()]
                else:
                    behavFeatDict[feature].append(np.mean(all_user_data, axis=0).tolist())
                    behavFeatDict[f"{feature}_std"].append(np.std(all_user_data, axis=0).tolist())
            tracks_processed.append(stimuli_i)

    return behavFeatDict, behavFeatDict_subj


folder_path = '../../data/web/responses/'  # Folder containing JSON and CSV files
labels_path = '../../data/web/slider_labels_ita.csv'
audio_paths_file = '../../data/web/audio_paths.csv'
# Load onset and duration times
try:
    with open("../../data/dataset_info/sub-XX_cofounds_runscat_stim_onset_times.1D", 'r') as file:
        time_onset_value = []
        time_dur_value = []
        filename_value = []
        next(file)  # Skip header

        for line in file:
            columns = line.strip().split()
            # Extract and store onset time, duration, and filename
            time_onset_value.append(int(columns[0]))
            time_dur_value.append(int(columns[1]))
            filename_value.append(columns[2])

except FileNotFoundError:
    print("Onset times file not found.")
    exit()

behavFeatDict, behavFeatDict_subj = load_and_plot_time_series(filename_value, folder_path, labels_path, audio_paths_file, time_onset_value, time_dur_value)
with open("../../data/stimuli/features/behavFeatDict.json", "w") as outfile:
    json.dump(behavFeatDict, outfile, indent=2)
savemat("../../data/stimuli/features/behavFeatDict_subj.mat", {'behavFeatDict_subj': behavFeatDict_subj})