"""Independently check the optical run archives and representative raw-frame replays."""

import argparse
import hashlib
from itertools import product
import json
from pathlib import Path

import numpy as np
from skimage.transform import iradon


METRICS = ('rmse', 'rmse_by_material', 'region_rmse_by_material')
ARMS = {'band_1': (slice(0, 1), [0]), 'band_2': (slice(1, 2), [1]), 'two_bands': (slice(2, 4), [0, 1])}


def read_verified(run, filename):
    manifest = json.loads((run/'manifest.json').read_text(encoding='utf-8'))
    with (run/filename).open('rb') as stream:
        assert hashlib.file_digest(stream, 'sha256').hexdigest() == manifest['data_sha256']
    with np.load(run/filename, allow_pickle=False) as data:
        return manifest, {key: data[key] for key in data.files}


def verify_maps(maps, truth, row):
    if row['status'] != 'ok':
        assert np.isnan(maps).all()
        return False
    assert np.isfinite(maps).all() and maps.min() >= 0
    error = maps - truth
    expected = [np.linalg.norm(error)/np.sqrt(error.size),
                [np.linalg.norm(z)/np.sqrt(z.size) for z in error],
                [np.linalg.norm(z[mask])/np.sqrt(mask.sum()) for z, mask in zip(error, truth > 0, strict=True)]]
    for key, value in zip(METRICS, expected, strict=True):
        np.testing.assert_allclose(row[key], value, rtol=0, atol=1e-12)
    return True


def audit_solver(run, baseline):
    m, arrays = read_verified(run, 'maps.npz')
    assert len(m['scenarios']) == 7 and m['adjoint_relative_error'] < 1e-12
    assert m['source_data_sha256'] == baseline['data_sha256']
    result = {method: {'scored': 0, 'failed': 0} for method in m['methods']}
    for case, scenario in enumerate(m['scenarios']):
        old = baseline['scenarios'][scenario['source_scenario_index']]
        for ci, cadence in enumerate(m['cadences']):
            for ai, arm in enumerate(m['arms']):
                for term, trial in enumerate(scenario['arms'][cadence][arm]['trials']):
                    pi, si = divmod(term, len(m['seeds']))
                    assert (trial['phantom'], trial['seed']) == (m['phantoms'][pi], m['seeds'][si])
                    for mi, method in enumerate(m['methods']):
                        row = trial[method]
                        checked = verify_maps(arrays['maps'][case, ci, ai, pi, si, mi], arrays['truth'][pi], row)
                        result[method]['scored' if checked else 'failed'] += 1
                        if method == 'fbp':
                            historical = old['trials'][term]['results'][cadence][arm]
                            assert historical['status'] == row['status'] and historical['invalid_rays'] == row['invalid_rays']
                            if checked:
                                assert abs(historical['rmse'] - row['rmse']) < 1e-12
    return result


def audit_optical(run, old_run=None):
    m, arrays = read_verified(run, 'predictions.npz')
    assert m['alignment_score_bin_range'] == [25, 665] and len(m['trials']) == 65
    if old_run:
        old, old_arrays = read_verified(old_run, 'predictions.npz')
        assert old['summary_by_method'] == m['summary_by_method']
        for key, values in old_arrays.items():
            np.testing.assert_array_equal(arrays[key], values)
    count = 0
    for index, trial in enumerate(m['trials']):
        train, holdout = trial['train_indices'], trial['holdout_indices']
        assert not set(train).intersection(holdout) and len(holdout) == 18
        observed = arrays['recorded_signal'][25:665, holdout]
        metrics = trial['interior_relative_rmse_by_method']
        for method, rmse in metrics.items():
            key = 'predicted_holdout_signal' if method == 'hamming_fbp' else f'predicted_{method}'
            predictions = arrays[key][index, 25:665]
            assert abs(np.linalg.norm(predictions-observed)/np.linalg.norm(observed) - rmse) < 1e-12
            count += 1
        if trial['alignment']['status'] != 'ok':
            assert np.isnan(arrays['predicted_hamming_fbp_aligned'][index]).all()
            assert np.isnan(arrays['predicted_angle_interpolation_aligned'][index]).all()
    full = m['alignment_summary']['spread_72']['interior_paired_means']
    assert [round(100*full['hamming_fbp'][key], 2) for key in ('uncorrected', 'aligned')] == [14.81, 9.80]
    assert [round(100*full['angle_interpolation'][key], 2) for key in ('uncorrected', 'aligned')] == [19.23, 5.50]
    assert m['alignment_summary']['spread_18']['fitted'] == 0
    return {'interior_scores': count, '72_view_means': full}


def audit_flats(run, baseline, raw):
    m, capacity = read_verified(run, 'split_readings.npz')
    assert m['source_data_sha256'] == baseline['data_sha256'] and len(m['archived_replay']) == 30
    angles = raw['angles_deg']
    comparison_count = independent_scores = 0
    for si, scenario in enumerate(m['archived_replay']):
        spectra = np.asarray(baseline['spectra'][scenario['setting']['spectrum']])
        for cadence, arms in scenario['arms'].items():
            for arm, results in arms.items():
                matrix = spectra[ARMS[arm][1]]
                inverse = np.linalg.inv(matrix) if len(matrix) == 2 else matrix.T / np.sum(matrix**2)
                plan = scenario['plans'][cadence][arm]
                assert plan == baseline['scenarios'][si]['plans'][cadence][arm]
                trials = results['records']
                assert [(r['phantom'], r['seed']) for r in trials] == list(product(baseline['phantoms'], baseline['seeds']))
                for method in ('pool', 'interpolate'):
                    assert results[method]['failed'] == sum(r[method]['status'] != 'ok' for r in trials)
                eligible = [seed for seed in baseline['seeds'] if all(
                    r['pool']['status'] == r['interpolate']['status'] == 'ok' for r in trials if r['seed'] == seed)]
                assert results['complete_seed_blocks'] == len(eligible)
                if eligible:
                    for metric in METRICS:
                        blocks = [np.mean([np.asarray(r['interpolate'][metric])-r['pool'][metric]
                                           for r in trials if r['seed'] == seed], axis=0) for seed in eligible]
                        np.testing.assert_allclose(results[f'paired_{metric}']['right_minus_left'], np.mean(blocks, axis=0), atol=1e-12)
                comparison_count += len(trials)
                if si not in (2, 11, 15):
                    continue
                for term, trial in enumerate(trials):
                    pi, rep = divmod(term, len(baseline['seeds']))
                    key = (si, pi, rep, ARMS[arm][0])
                    sample, flat = (raw[f'{kind}_{cadence}'][key] for kind in ('sample', 'flat'))
                    for method in ('pool', 'interpolate'):
                        if method == 'pool':
                            reference = flat.mean(-1, keepdims=True)
                        else:
                            reference = np.array([[np.interp(np.asarray(times) + plan['sample_duration']/2,
                                                            np.asarray(ref) + plan['flat_duration']/2, bins)
                                                   for bins in row] for row, times, ref in
                                                  zip(flat, plan['sample_start'], plan['flat_start'], strict=True)])
                        invalid = np.count_nonzero((sample <= 0) | (reference <= 0))
                        assert invalid == trial[method]['invalid_rays']
                        if invalid:
                            assert trial[method]['status'] == 'failed'
                            continue
                        attenuation = np.log((reference/plan['flat_duration']) / (sample/plan['sample_duration']))
                        lines = inverse @ attenuation.reshape(len(matrix), -1)
                        maps = np.maximum([iradon(row.reshape(64, len(angles)), theta=angles) for row in lines], 0)
                        independent_scores += verify_maps(maps, raw['truth'][pi], trial[method])
    assert len(m['detector_capacity_sensitivity']) == 54
    clips = 0
    for arm in m['detector_capacity_sensitivity']:
        p, prefix, cap = arm['plan'], arm['raw_prefix'], arm['ceiling_e']
        for name in ('sample', 'flat'):
            assert capacity[f'{prefix}_{name}'].shape == capacity[f'{prefix}_{name}_peak'].shape
            clips += int(np.count_nonzero(capacity[f'{prefix}_{name}_peak'] > cap))
        assert abs(sum(p[key] for key in ('sample_integration', 'flat_integration', 'frame_overhead',
                                          'band_switch', 'blank_cycle', 'angle_move'))-60) < 1e-12
        assert abs(p['frame_overhead'] - p['read_overhead']*(p['sample_frames']*p['sample_reads']+
                   p['flat_frames']*p['flat_reads'])) < 1e-12
    return {'paired_frame_records': comparison_count, 'independent_flat_scores': independent_scores,
            'capacity_arms': 54, 'capacity_clipped_groups': clips}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('reference', type=Path)
    parser.add_argument('flat', type=Path)
    parser.add_argument('optical', type=Path)
    parser.add_argument('solver', type=Path)
    parser.add_argument('--old-optical', type=Path)
    args = parser.parse_args()
    baseline, raw = read_verified(args.reference, 'readings.npz')
    print(json.dumps({'flat': audit_flats(args.flat, baseline, raw), 'alignment': audit_optical(args.optical, args.old_optical),
                      'solver': audit_solver(args.solver, baseline)}, indent=2))
