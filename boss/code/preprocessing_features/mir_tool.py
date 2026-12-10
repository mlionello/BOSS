import essentia
from essentia.standard import TensorflowPredictVGGish, TensorflowPredict2D
import essentia.standard as es

def mir_tool_acoustics(audio, onset, sampling_rate):
    # Initialize a pool to store all features
    pool = essentia.Pool()

    # Parameters for analysis
    window_size = 4096
    nfft = int(window_size / 2) + 1
    hop_size = 512

    # Initialize all Essentia feature extractors
    rms = es.RMS()
    hfc = es.HFC()
    mfcc = es.MFCC(inputSize=nfft)
    contrast = es.SpectralContrast(frameSize=window_size)
    rolloff = es.RollOff()
    loudness = es.Loudness()
    centroid = es.Centroid(range=0.11)

    # Windowing and Spectrum extraction
    spectrum = es.Spectrum(size=window_size)
    windowing = es.Windowing(type='hamming', size=window_size, zeroPadding=0)

    # Frame-based feature extraction
    for fstart in range(0, audio.shape[1] - window_size, hop_size):
        frame = audio[:, fstart : fstart + window_size]    # Calculate the start and end times for the frame relative to the onset
        frame_start_time = fstart / sampling_rate
        frame_end_time = (window_size + fstart) / sampling_rate
        real_frame_start_time = frame_start_time + onset
        real_frame_end_time = frame_end_time + onset

        # Compute the spectrum of the windowed frame
        frame_spectrumL = spectrum(windowing(frame[0,:]))
        frame_spectrumR = spectrum(windowing(frame[1,:]))

        # Add features to the pool
        pool.add('rms', [rms(frame_spectrumL), rms(frame_spectrumR)])
        pool.add('loudness', [loudness(frame_spectrumL), loudness(frame_spectrumR)])
        pool.add('centroid', [centroid(frame_spectrumL), centroid(frame_spectrumR)])
        pool.add('rolloff', [rolloff(frame_spectrumL), rolloff(frame_spectrumR)])
        pool.add('hfc', [hfc(frame_spectrumL), hfc(frame_spectrumR)])
        energyL, mfcc_coeffsL = mfcc(frame_spectrumL)
        energyR, mfcc_coeffsR = mfcc(frame_spectrumR)
        for c in range(len(energyL)):
            pool.add(f'mfcc_energy{c}', [float(energyL[c]), float(energyR[c])])
        for c in range(len(mfcc_coeffsL)):
            pool.add(f'mfcc_coeffs{c}', [float(mfcc_coeffsL[c]), float(mfcc_coeffsR[c])])
        spectral_contrastL, spectral_valleyL = contrast(frame_spectrumL)
        spectral_contrastR, spectral_valleyR = contrast(frame_spectrumR)
        for c in range(len(spectral_contrastL)):
            pool.add(f'spectral_contrast{c}', [float(spectral_contrastL[c]), float(spectral_contrastR[c])])
            pool.add(f'spectral_valley{c}', [float(spectral_valleyL[c]), float(spectral_valleyR[c])])
        pool.add('frame_start_time', frame_start_time)
        pool.add('global_onset_time', real_frame_start_time)
        pool.add('global_offset_time', real_frame_end_time)
        pool.add('frame_end_time', frame_end_time)

    # Extract the names of descriptors from the pool and convert to dictionary format
    keys = pool.descriptorNames()
    # Convert arrays to lists for JSON serialization
    soundFeatDict = {k: pool[k][0] if isinstance(pool[k], list) else pool[k].tolist() for k in keys}

    return soundFeatDict


def mir_tool_emo_models(audio16):
    # Initialize the embedding model
    embedding_model = TensorflowPredictVGGish(graphFilename="model/audioset-vggish-3.pb",
                                              output="model/vggish/embeddings")

    # Initialize the list of additional prediction models
    model_list = [
        TensorflowPredict2D(graphFilename="weights/deam-audioset-vggish-2.pb", output="model/Identity"),
        TensorflowPredict2D(graphFilename="weights/emomusic-audioset-vggish-2.pb", output="model/Identity"),
        TensorflowPredict2D(graphFilename="weights/mood_happy-audioset-vggish-1.pb", output="model/Softmax"),
        TensorflowPredict2D(graphFilename="weights/mood_sad-audioset-vggish-1.pb", output="model/Softmax"),
        TensorflowPredict2D(graphFilename="weights/mood_aggressive-audioset-vggish-1.pb", output="model/Softmax"),
        TensorflowPredict2D(graphFilename="weights/danceability-audioset-vggish-1.pb", output="model/Softmax"),
    ]

    model_labelsa = ['deamVA', 'emoVA', 'happy', 'sad', 'aggressive', 'danceability']

    # Pre-process the audio for deep learning model embedding predictions
    embeddings = embedding_model(audio16)
    emoFeatDict = dict()

    # Model-based predictions using embeddings
    for i, model in enumerate(model_list):
        model_pred = model(embeddings)
        for j in range(model_pred.shape[1]):
            emoFeatDict.update({f'model_{model_labelsa[i]}_{j}': model_pred[:, j].tolist()})

    return emoFeatDict
