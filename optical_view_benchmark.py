"""Compare angle coverage on held-out projections of a published optical scan."""

from datetime import datetime, timezone
import json
from pathlib import Path

import numpy as np
from skimage.transform import radon

from material_reconstruction import filtered_backprojection
from published_optical_pilot import SCANS, ZIP_MD5
from run_archive import file_sha256, save_array_run


def view_selections(holdout_offset):
    indices = np.arange(90)
    holdout = indices[holdout_offset::5]
    available = np.setdiff1d(indices, holdout)
    selections = []
    for budget, positions in ((18, 4), (36, 2)):
        for position in range(positions):
            start = position * budget
            selections.extend([
                ('spread', available[position::positions]),
                ('clustered', available[start:start + budget]),
            ])
    selections.append(('spread', available))
    return holdout, selections


def run_optical_view_benchmark(replay_directory, root='runs'):
    replay_directory = Path(replay_directory).resolve()
    manifest_path = replay_directory / 'manifest.json'
    replay = json.loads(manifest_path.read_text(encoding='utf-8'))
    reconstruction = replay_directory / 'reconstruction.npz'
    replay_hash = file_sha256(reconstruction)
    if (replay.get('source_archive_md5') != ZIP_MD5
            or replay.get('data_sha256') != replay_hash
            or replay.get('scans', {}).get('scan_90', {}).get('source_member') != SCANS['scan_90']):
        raise ValueError('input must be an intact replay from the published optical CT pilot')
    with np.load(reconstruction, allow_pickle=False) as data:
        signal = data['scan_90_sinogram']
        angles = data['scan_90_angles_deg']
    if (signal.shape != (690, 90) or not np.isfinite(signal).all()
            or not np.array_equal(angles, np.arange(90) * 2)):
        raise ValueError('expected the finite 690-bin scan with nominal 0 to 178 degree views')

    trials = []
    predictions = []
    for offset in range(5):
        holdout, selections = view_selections(offset)
        observed = signal[:, holdout]
        rms_signal = np.sqrt(np.mean(observed**2))
        if rms_signal == 0:
            raise ValueError('held-out signal RMS must be positive')
        for strategy, train in selections:
            image = filtered_backprojection(
                signal[:, train][None], angles[train], signal.shape[0],
                filter_name='hamming',
            )[0]
            predicted = radon(image, theta=angles[holdout], circle=True, preserve_range=True)
            residual = predicted - observed
            trials.append({
                'holdout_offset': offset, 'strategy': strategy, 'training_view_count': len(train),
                'train_indices': train.tolist(), 'holdout_indices': holdout.tolist(),
                'heldout_relative_rmse': float(np.sqrt(np.mean(residual**2)) / rms_signal),
            })
            predictions.append(predicted)

    grouped = {}
    for trial in trials:
        key = f"{trial['strategy']}_{trial['training_view_count']}"
        grouped.setdefault(key, []).append(trial['heldout_relative_rmse'])
    summary = {
        key: {'mean': float(np.mean(errors)), 'min': min(errors), 'max': max(errors)}
        for key, errors in grouped.items()
    }

    # The edges are detector positions, with no independently measured blank available.
    edges = np.concatenate([signal[:80], signal[-80:]], axis=0).mean(axis=0)
    report = {
        'schema_version': 1,
        'timestamp_utc': datetime.now(timezone.utc).isoformat(),
        'benchmark': 'published_optical_view_selection',
        'dataset_doi': '10.5281/zenodo.23484086',
        'source_archive_sha256': replay['source_archive_sha256'],
        'replay_manifest_sha256': file_sha256(manifest_path),
        'replay_data_sha256': replay_hash,
        'analysis_code_sha256': file_sha256(__file__),
        'method': 'Exploratory five-fold comparison on one measured scan. Hold out every fifth '
                  'view. Reconstruct from the selected remaining views using Hamming FBP and '
                  'score the forward-projected signal on the held-out views. Relative RMSE is '
                  'normalized by the observed held-out signal RMS.',
        'measurement_limits': 'The recording is one uncalibrated detector-voltage scan. '
                              'Angles are nominal. The comparison measures prediction of unseen '
                              'voltages in the same scan and gives no recovered material accuracy '
                              'or photon dose. Folds share measured views across trials.',
        'outer_detector_mean_voltage_even_columns': float(edges[::2].mean()),
        'outer_detector_mean_voltage_odd_columns': float(edges[1::2].mean()),
        'summary': summary,
        'trials': trials,
    }
    arrays = {'recorded_signal': signal, 'angles_deg': angles,
              'predicted_holdout_signal': np.stack(predictions)}
    return save_array_run(Path(root) / 'optical_view_benchmark', 'predictions.npz', arrays, report)
