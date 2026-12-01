"""Replay a reference-exposure study with an independent flat and RMSE calculation."""

import argparse
import hashlib
from itertools import product
import json
from pathlib import Path

import numpy as np
from skimage.transform import iradon


CADENCES = {'shared': 2, 'periodic': 5, 'per_angle': 60}
ARMS = {'band_1': (slice(0, 1), [0]), 'band_2': (slice(1, 2), [1]), 'two_bands': (slice(2, 4), [0, 1])}
TIME_COMPONENTS = ('frame_overhead', 'band_switch', 'blank_cycle', 'angle_move', 'sample_integration', 'flat_integration')


def ratios(sample, flat, plan, name):
    # Work with rates and explicit interpolation brackets independently of the production input API.
    flat_rate = flat / plan['flat_duration']
    if name == 'shared':
        flat_rate = flat_rate.sum(axis=-1, keepdims=True) / 2
    if name == 'periodic':
        predicted = []
        for row, start, anchors in zip(flat_rate, plan['sample_start'], plan['flat_start'], strict=True):
            sample_time = np.array(start) + plan['sample_duration']/2
            flat_time = np.array(anchors) + plan['flat_duration']/2
            assert np.all((sample_time > flat_time[0]) & (sample_time < flat_time[-1]))
            right = np.searchsorted(flat_time, sample_time, side='right')
            left = right - 1
            weight = (sample_time - flat_time[left]) / (flat_time[right] - flat_time[left])
            predicted.append(row[:, left]*(1-weight) + row[:, right]*weight)
        flat_rate = np.stack(predicted)
    return sample / plan['sample_duration'], flat_rate


def audit(run):
    manifest = json.loads((run/'manifest.json').read_text(encoding='utf-8'))
    with (run/'readings.npz').open('rb') as stream:
        assert hashlib.file_digest(stream, 'sha256').hexdigest() == manifest['data_sha256']
    with np.load(run/'readings.npz', allow_pickle=False) as data:
        phantoms = manifest['phantoms']
        seeds = manifest['seeds']
        designs = manifest['scenarios']
        assert phantoms == ['holdout_1', 'holdout_2'] and seeds == list(range(9101, 9109)) and len(designs) == 30
        assert len({json.dumps(s['setting'], sort_keys=True) for s in designs}) == 30
        truth, angles = data['truth'], data['angles_deg']
        np.testing.assert_array_equal(angles, np.arange(60)*3)
        shape = (len(designs), len(phantoms), len(seeds), 4, 64)
        for name, anchors in CADENCES.items():
            assert data[f'sample_{name}'].shape == (*shape, 60) and data[f'flat_{name}'].shape == (*shape, anchors)
        raw = {key: data[key] for key in data.files if key.startswith(('sample_', 'flat_'))}
    cases = failed = 0
    max_gap = 0.0
    for i, scenario in enumerate(designs):
        expected_pairs = list(product(phantoms, seeds))
        trials = scenario['trials']
        assert [(t['phantom'], t['seed']) for t in trials] == expected_pairs
        coefficients = np.array(manifest['spectra'][scenario['setting']['spectrum']])
        for cadence in CADENCES:
            for arm, (slots, bands) in ARMS.items():
                plan = scenario['plans'][cadence][arm]
                assert abs(sum(plan[key] for key in TIME_COMPONENTS) - 60) < 1e-12
                assert plan['sample_frames'] == 60*len(bands) and plan['flat_frames'] == CADENCES[cadence]*len(bands)
                assert abs(plan['sample_frames']*plan['sample_duration'] - plan['sample_integration']) < 1e-12
                assert abs(plan['flat_frames']*plan['flat_duration'] - plan['flat_integration']) < 1e-12
                matrix = coefficients[bands]
                inverse = (np.linalg.inv(matrix) if len(bands) == 2 else matrix.T / (matrix @ matrix.T)[0, 0])
                scored = []
                invalid_total = 0
                for trial, (phantom, seed) in zip(trials, expected_pairs, strict=True):
                    pi, si = phantoms.index(phantom), seeds.index(seed)
                    key = (i, pi, si, slots)
                    sample, flat = ratios(raw[f'sample_{cadence}'][key], raw[f'flat_{cadence}'][key], plan, cadence)
                    invalid = int(np.count_nonzero((sample <= 0) | (flat <= 0)))
                    expected = trial['results'][cadence][arm]
                    assert invalid == expected['invalid_rays']
                    invalid_total += invalid
                    cases += 1
                    if invalid:
                        assert expected['status'] == 'failed' and expected['rmse'] is None
                        failed += 1
                        continue
                    attenuation = -np.log(sample/flat)
                    materials = np.einsum('mb,bda->mda', inverse, attenuation)
                    maps = np.maximum([iradon(m, theta=angles, output_size=64) for m in materials], 0)
                    errors = (maps - truth[pi])**2
                    rmse = float(np.sqrt(errors.mean()))
                    assert expected['status'] == 'ok'
                    np.testing.assert_allclose(np.sqrt(errors.mean(axis=(1, 2))), expected['rmse_by_material'],
                                               rtol=0, atol=1e-12)
                    max_gap = max(max_gap, abs(rmse - expected['rmse']))
                    scored.append(rmse)
                official = scenario['summary']['by_cadence'][cadence][arm]
                assert official['successful'] == len(scored) and official['trials'] == len(expected_pairs)
                assert official['invalid_rays'] == invalid_total
                if len(scored) == len(expected_pairs):
                    assert abs(np.mean(scored) - official['mean_rmse']) < 1e-12
                else:
                    assert official['mean_rmse'] is None
    assert max_gap < 1e-12
    return {'audited_trials': cases, 'successes': cases - failed, 'failures': failed, 'max_absolute_rmse_difference': max_gap}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run', type=Path)
    print(json.dumps(audit(parser.parse_args().run), indent=2))
