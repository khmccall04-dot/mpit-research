"""Audit a saved study using direct normalization and normal-equation ridge solves."""

import argparse
from collections import defaultdict
from hashlib import file_digest
from itertools import product
import json
from pathlib import Path

import numpy as np
from skimage.transform import iradon


def _rmse(counts, incident, matrix, strength, angles, truth):
    if np.any(counts <= 0):
        return None
    logged = -np.log(counts / incident[:, None, None])
    if matrix.shape[0] == 1:
        inverse = matrix.T / np.sum(matrix ** 2)
    elif strength == 0:
        inverse = np.linalg.inv(matrix)
    else:
        penalty = strength * np.linalg.norm(matrix, ord=2)
        inverse = np.linalg.solve(matrix.T @ matrix + penalty ** 2 * np.eye(2), matrix.T)
    paths = (inverse @ logged.reshape(matrix.shape[0], -1)).reshape(2, *counts.shape[1:])
    maps = np.stack([iradon(path, theta=angles, circle=True, filter_name='ramp', output_size=truth.shape[1])
                     for path in paths]).clip(0, None)
    return float(np.sqrt(np.mean((maps - truth) ** 2)))


def _mean(values):
    return None if None in values else float(np.mean(values))


def audit_regularization_study(run):
    run = Path(run)
    report = json.loads((run / 'manifest.json').read_text(encoding='utf-8'))
    if report['scientific_status'] != 'synthetic holdout benchmark':
        raise ValueError('expected a synthetic holdout study')
    with (run / 'counts.npz').open('rb') as raw:
        if file_digest(raw, 'sha256').hexdigest() != report['data_sha256']:
            raise ValueError('raw counts checksum differs from the manifest')
        raw.seek(0)
        with np.load(raw, allow_pickle=False) as data:
            arrays = {key: data[key] for key in data.files}

    split_seeds = {'development': report['development_seeds'], 'holdout': report['holdout_seeds']}
    if set(split_seeds['development']) & set(split_seeds['holdout']):
        raise ValueError('development and holdout seeds overlap')
    matrices = {name: np.asarray(values) for name, values in report['true_coefficients_per_pixel'].items()}
    pattern = np.asarray(report['calibration_pattern'])
    angles = arrays['angles_deg']
    selection = {(row['spectrum'], row['photons_per_ray_total']): row for row in report['selection']}
    summaries = {(row['spectrum'], row['photons_per_ray_total'], row['calibration_offset']): row
                 for row in report['holdout_summaries']}
    offsets = sorted({key[-1] for key in summaries})
    if (len(selection) != len(report['selection']) or len(summaries) != len(report['holdout_summaries'])
            or set(summaries) != {(*key, offset) for key, offset in product(selection, offsets)}):
        raise ValueError('the study design or summaries are incomplete or duplicated')
    differences = []
    evaluated = 0

    def check(actual, recorded):
        if actual is None or recorded is None:
            if actual != recorded:
                raise ValueError('independent run disagrees about whether a reconstruction succeeded')
        else:
            np.testing.assert_allclose(actual, recorded, rtol=1e-9, atol=1e-11)
            differences.append(abs(actual - recorded))

    selected = {}
    means = defaultdict(list)
    for split, seeds in split_seeds.items():
        phantoms = [name for name in report['phantoms'] if name.startswith(split + '_')]
        expected = set(product(selection, phantoms, seeds, offsets))
        seen = set()
        for row in report[f'{split}_trials']:
            spectrum, photons, offset = row['spectrum'], row['photons_per_ray_total'], row['calibration_offset']
            name, seed = row['phantom'], row['seed']
            key = ((spectrum, photons), name, seed, offset)
            if key not in expected or key in seen:
                raise ValueError('a trial is duplicated or outside the declared design')
            seen.add(key)
            raw_counts = arrays[f'{name}_{spectrum}_{photons}_counts'][seeds.index(seed)]
            incident = np.array([photons // 2, photons - photons // 2])
            bounds = np.stack([incident, photons - incident])[:, :, None, None]
            if np.any((raw_counts < 0) | (raw_counts > bounds)):
                raise ValueError('raw counts exceed the incident photon budget')
            matrix = matrices[spectrum] * (1 + offset * pattern)
            truth = arrays[f'{name}_truth']
            if split == 'development':
                for candidate in row['candidates']:
                    strength = candidate['ridge_strength']
                    if candidate['photons_per_ray'] != incident.tolist():
                        raise ValueError('a development candidate records an inconsistent photon split')
                    value = _rmse(raw_counts[0], incident, matrix, strength, angles, truth)
                    check(value, candidate['rmse'])
                    means[(spectrum, photons, strength)].append(value)
                    evaluated += 1
            else:
                strength = selected[(spectrum, photons)]
                if row['selected_strength'] != strength:
                    raise ValueError('a holdout trial did not use the development selection')
                full = raw_counts.sum(axis=0)
                values = {
                    'band_1': _rmse(full[:1], np.array([photons]), matrix[:1], 0, angles, truth),
                    'band_2': _rmse(full[1:], np.array([photons]), matrix[1:], 0, angles, truth),
                    'two_bands': _rmse(raw_counts[0], incident, matrix, 0, angles, truth),
                    'selected_ridge': None if strength is None else _rmse(raw_counts[0], incident, matrix,
                                                                           strength, angles, truth),
                }
                for arm, value in values.items():
                    photon_budget = [photons] if arm in ('band_1', 'band_2') else incident.tolist()
                    if arm != 'selected_ridge' or strength is not None:
                        if row['results'][arm]['photons_per_ray'] != photon_budget:
                            raise ValueError('a holdout arm records an inconsistent photon budget')
                    check(value, row['results'][arm]['rmse'])
                    means[(spectrum, photons, offset, arm)].append(value)
                    evaluated += 1
        if seen != expected:
            raise ValueError('the trial list is incomplete')

        if split == 'development':
            for (spectrum, photons), row in selection.items():
                scores = {}
                for parameter, logged_mean in row['development_mean_rmse'].items():
                    strength = float(parameter)
                    values = means[(spectrum, photons, strength)]
                    if len(values) != len(phantoms) * len(seeds) * len(offsets):
                        raise ValueError('a ridge candidate is missing or duplicated')
                    scores[strength] = _mean(values)
                    check(scores[strength], logged_mean)
                best = min((strength for strength, value in scores.items() if value is not None),
                           key=lambda strength: (scores[strength], strength), default=None)
                if best != row['selected_strength']:
                    raise ValueError('the recorded strength was not selected by the development rule')
                selected[(spectrum, photons)] = best
            means.clear()

    for key, row in summaries.items():
        for arm, recorded in row['mean_rmse'].items():
            check(_mean(means[(*key, arm)]), recorded)
    return {'status': 'audit passed', 'raw_counts_sha256': report['data_sha256'],
            'recomputed_scores': evaluated, 'max_absolute_rmse_difference': max(differences, default=0.0)}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run', type=Path, help='Study directory containing manifest.json and counts.npz.')
    print(json.dumps(audit_regularization_study(parser.parse_args().run), indent=2))
