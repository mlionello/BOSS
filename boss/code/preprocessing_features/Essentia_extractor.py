from pathlib import Path
import json
import librosa
import os
from mir_tool import mir_tool_emo_models, mir_tool_acoustics
import essentia.standard as es

os.environ["OMP_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["VECLIB_MAXIMUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

# Define the path for audio files
audioPath = Path('../../data/stimuli/audio')


def get_audio_files(directory_path):
    # Ensure the provided path is a directory
    if not os.path.isdir(directory_path):
        print(f"{directory_path} is not a valid directory.")
        return []

    # Get a list of all files in the directory, filtering .wav files
    audio_files = [file for file in os.listdir(directory_path) if file.endswith(".wav")]
    # Sort the files alphabetically
    return sorted(audio_files)


def iterate_audio_files(list_audio_files, t_onset_series, t_duration_series):
    soundFeatDict = dict()
    emoFeatDict = dict()
    tracks_processed = []
    for j, stimuli_i in enumerate(list_audio_files):
        try:
            if stimuli_i in tracks_processed:
                prev_pos = tracks_processed.index(stimuli_i)
                for key, value in soundFeatDict.items():
                    soundFeatDict_tmp = value[prev_pos]
                    soundFeatDict[key].append(soundFeatDict_tmp)
                for key, value in emoFeatDict.items():
                    emoFeatDict_tmp = value[prev_pos]
                    emoFeatDict[key].append(emoFeatDict_tmp)
                continue
            audio, sr = librosa.load(audioPath / stimuli_i, mono=False)
            audio16 = es.MonoLoader(filename=str(audioPath / stimuli_i), sampleRate=16000, resampleQuality=4)()
            print(f"Processing {stimuli_i} with shape {audio.shape} and sample rate {sr}", end=' ')
            print(f"Duration from onset: {t_duration_series[j]} seconds", end=' ')
            print(f"Audio duration in seconds: { audio.shape[1] / sr}")

            # Extract features for left and right channels
            soundFeatDict_tmp = mir_tool_acoustics(audio, t_onset_series[j], sr)
            emoFeatDict_tmp = mir_tool_emo_models(audio16)

            # Concatenate values for each field in dictionaries
            for key, value in soundFeatDict_tmp.items():
                if key not in soundFeatDict:
                    soundFeatDict[key] = [value]
                else:
                    soundFeatDict[key].append(value)
            for key, value in emoFeatDict_tmp.items():
                if key not in emoFeatDict:
                    emoFeatDict[key] = [value]
                else:
                    emoFeatDict[key].append(value)

            print('')
            tracks_processed.append(stimuli_i)

        except Exception as e:
            print(f"Error processing {stimuli_i}: {e}")
            continue  # Skip problematic files

    return soundFeatDict, emoFeatDict


if __name__ == "__main__":
    # Obtain sorted audio files
    list_audio_files = get_audio_files(audioPath)

    # Load onset and duration times
    try:
        with open("../../data/dataset_info/sub-02_cofounds_runscat_stim_onset_times.1D", 'r') as file:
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

    # Iterate over audio files to extract features
    soundFeatDict, emoFeatDict = iterate_audio_files(filename_value, time_onset_value, time_dur_value)

    # Save the feature dictionaries to JSON files
    with open("../../data/stimuli/features/soundFeatDict.json", "w") as outfile:
        json.dump(soundFeatDict, outfile, indent=2)
    with open("../../data/stimuli/features/emoFeatDict.json", "w") as outfile:
        json.dump(emoFeatDict, outfile, indent=2)

    print("Feature extraction and saving completed.")
