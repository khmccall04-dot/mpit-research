"""Compare angle coverage on held-out projections of a published optical scan."""

from datetime import datetime, timezone
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import shift
from scipy.optimize import minimize_scalar
from skimage.transform import iradon_sart, radon

from material_reconstruction import filtered_backprojection
from published_optical_pilot import SCANS, ZIP_MD5
from run_archive import file_sha256, save_array_run


SCORE_BINS = slice(25, 665)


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


def _interpolate(training, train, holdout):
    return np.stack([np.interp(holdout, train, row) for row in training])


def estimate_parity_shift(training, train, angles):
    """Fit odd-to-even detector translation from opposite-parity training brackets."""
    train_angles = np.asarray(angles)[train]
    pairs = [[], []]
    for column, (index, angle) in enumerate(zip(train, train_angles, strict=True)):
        opposite = (train % 2) != (index % 2)
        left = np.flatnonzero(opposite & (train_angles < angle))
        right = np.flatnonzero(opposite & (train_angles > angle))
        if not left.size or not right.size:
            continue
        lo, hi = left[-1], right[0]
        span = train_angles[hi] - train_angles[lo]
        if span <= 16:
            weight = (angle - train_angles[lo]) / span
            reference = (1-weight)*training[:, lo] + weight*training[:, hi]
            pairs[index % 2].append(training[:, column])
            pairs[1-index % 2].append(reference)
    count = len(pairs[0])
    if count < 3:
        return {'status': 'insufficient brackets', 'brackets': count, 'odd_to_even_bins': None}
    even, odd = (np.stack(group, axis=1) for group in pairs)

    def loss(delta):
        shifted = shift(odd, (delta, 0), order=1, mode='nearest')
        return float(np.mean((shifted[40:650] - even[40:650])**2))

    grid = np.arange(-25, 26, dtype=float)
    scores = np.array([loss(delta) for delta in grid])
    best = int(np.argmin(scores))
    if np.ptp(scores) <= 1e-14 * max(1, np.mean(even**2)):
        return {'status': 'unidentifiable profile', 'brackets': count, 'odd_to_even_bins': None}
    if best in (0, len(grid)-1):
        return {'status': 'shift at search boundary', 'brackets': count, 'odd_to_even_bins': None}
    target = grid[best]
    solution = minimize_scalar(loss, bounds=(target-1.5, target+1.5), method='bounded')
    if not solution.success or abs(solution.x) > 25:
        return {'status': 'shift fit did not converge within support', 'brackets': count, 'odd_to_even_bins': None}
    return {'status': 'ok', 'brackets': count, 'odd_to_even_bins': float(solution.x)}


def _shift_odd(sinogram, indices, delta):
    output = sinogram.copy()
    odd = indices % 2 == 1
    output[:, odd] = shift(output[:, odd], (delta, 0), order=1, mode='nearest')
    return output


def predict_aligned_views(training, train, holdout, angles):
    """Align training profiles and return predictions to the measured detector frame."""
    diagnostic = estimate_parity_shift(training, train, angles)
    delta = diagnostic['odd_to_even_bins']
    if delta is None:
        return diagnostic, {}
    aligned = _shift_odd(training, train, delta)
    fbp = filtered_backprojection(aligned[None], angles[train], training.shape[0], filter_name='hamming')[0]
    predictions = {'hamming_fbp_aligned': radon(fbp, theta=angles[holdout], circle=True, preserve_range=True),
                   'angle_interpolation_aligned': _interpolate(aligned, train, holdout)}
    return diagnostic, {name: _shift_odd(values, holdout, -delta) for name, values in predictions.items()}


def predict_views(training, train, holdout, angles):
    """Predict voltages using only the supplied training columns."""
    fbp = filtered_backprojection(training[None], angles[train], training.shape[0], filter_name='hamming')[0]
    sart = iradon_sart(training, theta=angles[train])
    parity = np.empty((training.shape[0], len(holdout)))
    for group in (0, 1):
        source = train % 2 == group
        targets = holdout % 2 == group
        if not np.any(source):
            raise ValueError('same-parity interpolation requires training views of both parities')
        parity[:, targets] = _interpolate(training[:, source], train[source], holdout[targets])
    return {'hamming_fbp': radon(fbp, theta=angles[holdout], circle=True, preserve_range=True),
            'one_sart_iteration': radon(sart, theta=angles[holdout], circle=True, preserve_range=True),
            'angle_interpolation': _interpolate(training, train, holdout),
            'same_parity_interpolation': parity}


def _summary(groups):
    return {key: {'mean': float(np.mean(errors)), 'min': min(errors), 'max': max(errors)}
            for key, errors in groups.items()}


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
    predictions = {}
    aligned_predictions = {'hamming_fbp_aligned': [], 'angle_interpolation_aligned': []}
    four_nearest_rmse = []
    for offset in range(5):
        holdout, selections = view_selections(offset)
        observed = signal[:, holdout]
        rms_signal = np.sqrt(np.mean(observed**2))
        if rms_signal == 0:
            raise ValueError('held-out signal RMS must be positive')
        for strategy, train in selections:
            training = signal[:, train]
            estimates = predict_views(training, train, holdout, angles)
            alignment, adjusted = predict_aligned_views(training, train, holdout, angles)
            scores = {method: float(np.sqrt(np.mean((predicted - observed)**2)) / rms_signal)
                      for method, predicted in estimates.items()}
            rms_interior = np.sqrt(np.mean(observed[SCORE_BINS]**2))
            if rms_interior == 0:
                raise ValueError('held-out interior signal RMS must be positive')
            interior = {method: float(np.sqrt(np.mean((predicted[SCORE_BINS] - observed[SCORE_BINS])**2)) / rms_interior)
                        for method, predicted in {**estimates, **adjusted}.items()}
            trials.append({
                'holdout_offset': offset, 'strategy': strategy, 'training_view_count': len(train),
                'train_indices': train.tolist(), 'holdout_indices': holdout.tolist(),
                'heldout_relative_rmse': scores['hamming_fbp'],
                'heldout_relative_rmse_by_method': scores,
                'alignment': alignment,
                'interior_relative_rmse_by_method': interior,
                'aligned_relative_rmse_all_bins': {method: float(np.sqrt(np.mean((predicted-observed)**2)) / rms_signal)
                                                   for method, predicted in adjusted.items()},
            })
            for method, predicted in estimates.items():
                predictions.setdefault(method, []).append(predicted)
            for method, values in aligned_predictions.items():
                values.append(adjusted.get(method, np.full(observed.shape, np.nan)))
            if len(train) == 72:
                nearest = np.argsort(np.abs(train[:, None] - holdout), axis=0, kind='stable')[:4]
                estimate = training[:, nearest].mean(axis=1)
                four_nearest_rmse.append(float(np.sqrt(np.mean((estimate - observed)**2)) / rms_signal))

    grouped = {}
    for trial in trials:
        key = f"{trial['strategy']}_{trial['training_view_count']}"
        for method, error in trial['heldout_relative_rmse_by_method'].items():
            grouped.setdefault(method, {}).setdefault(key, []).append(error)
    method_summary = {method: _summary(groups) for method, groups in grouped.items()}
    alignment_summary = {}
    for key in grouped['hamming_fbp']:
        subset = [trial for trial in trials if f"{trial['strategy']}_{trial['training_view_count']}" == key]
        fitted = [trial for trial in subset if trial['alignment']['status'] == 'ok']
        by_method = {}
        for method in ('hamming_fbp', 'angle_interpolation'):
            pairs = [[trial['interior_relative_rmse_by_method'][candidate] for candidate in (method, f'{method}_aligned')]
                     for trial in fitted]
            by_method[method] = (dict(zip(('uncorrected', 'aligned'), np.mean(pairs, axis=0).tolist())) if pairs else None)
        alignment_summary[key] = {'fitted': len(fitted), 'total': len(subset), 'interior_paired_means': by_method}

    # The edges are detector positions, with no independently measured blank available.
    edges = np.concatenate([signal[:80], signal[-80:]], axis=0).mean(axis=0)
    report = {
        'schema_version': 3,
        'timestamp_utc': datetime.now(timezone.utc).isoformat(),
        'benchmark': 'published_optical_view_selection',
        'dataset_doi': '10.5281/zenodo.23484086',
        'source_archive_sha256': replay['source_archive_sha256'],
        'replay_manifest_sha256': file_sha256(manifest_path),
        'replay_data_sha256': replay_hash,
        'analysis_code_sha256': file_sha256(__file__),
        'method': 'Five-fold voltage prediction on one measured scan with Hamming FBP, one native SART '
                  'iteration, ordinary angle interpolation and same-parity interpolation. Relative RMSE '
                  'uses the observed held-out voltage RMS. Summaries give each trial equal weight.',
        'measurement_limits': 'The recording is one uncalibrated detector-voltage scan. '
                              'Angles are nominal. The comparison measures prediction of unseen '
                              'voltages in the same scan and gives no recovered material accuracy '
                              'or photon dose. Folds share measured views across trials.',
        'sart_support': 'Forward-projected the native SART image with circle=True, as in the review. '
                        'The library reports nonzero values outside its assumed circular support.',
        'outer_detector_mean_voltage_even_columns': float(edges[::2].mean()),
        'outer_detector_mean_voltage_odd_columns': float(edges[1::2].mean()),
        'summary': method_summary['hamming_fbp'],
        'summary_by_method': method_summary,
        'alignment_summary': alignment_summary,
        'alignment_method': 'Opposite-parity training brackets span at most 16 degrees. Fit on bins [40:650] '
                            'from at least three brackets, score the original predictions and the inverse-shifted '
                            'predictions on the same held-out bins [25:665]. A failed fit leaves aligned outputs unavailable.',
        'alignment_score_bin_range': [SCORE_BINS.start, SCORE_BINS.stop],
        'four_nearest_angle_control_72_views': {'fold_relative_rmse': four_nearest_rmse,
                                               'mean_relative_rmse': float(np.mean(four_nearest_rmse))},
        'trials': trials,
    }
    arrays = {'recorded_signal': signal, 'angles_deg': angles,
              'predicted_holdout_signal': np.stack(predictions['hamming_fbp'])}
    arrays.update({f'predicted_{method}': np.stack(values) for method, values in predictions.items()
                   if method != 'hamming_fbp'})
    arrays.update({f'predicted_{method}': np.stack(values) for method, values in aligned_predictions.items()})
    return save_array_run(Path(root) / 'optical_view_benchmark', 'predictions.npz', arrays, report)
