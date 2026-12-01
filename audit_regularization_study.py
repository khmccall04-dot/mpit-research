"""Audit a saved study using direct normalization and normal-equation ridge solves."""

import argparse
from collections import defaultdict
from hashlib import file_digest
from itertools import product
import json
from pathlib import Path

import numpy as np
from skimage.transform import iradon

from regularization_design import (CALIBRATION_OFFSETS, CALIBRATION_PATTERN, DESIGN_ID, DETECTORS, HOLDOUT_ARMS,
                                   PHANTOMS, PHOTON_BUDGETS, RIDGE_STRENGTHS, SEEDS, SPECTRA, SPLIT_PHANTOMS)


def _rmse(counts, incident, matrix, strength, angles, truth):
    invalid = int(np.count_nonzero(counts <= 0))
    if invalid:
        return None, None, invalid, 'invalid rays'
    if np.linalg.matrix_rank(matrix) != matrix.shape[0]:
        return None, None, 0, 'rank deficient'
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
    if not np.isfinite(maps).all():
        return None, None, 0, 'nonfinite reconstruction'
    squared = (maps - truth) ** 2
    return float(np.sqrt(squared.mean())), np.sqrt(squared.mean(axis=(1, 2))), 0, None


def _mean(values):
    if not values:
        raise ValueError('cannot summarize a missing set of scores')
    return None if None in values else float(np.mean(values))


def _index(rows, fields, expected):
    indexed = {tuple(row[field] for field in fields): row for row in rows}
    if len(rows) != len(indexed) or set(indexed) != expected:
        raise ValueError(f'the required study design is incomplete, duplicated or unexpected for {fields}')
    return indexed


def _check_truth(name, truth):
    row, col = np.ogrid[-DETECTORS//2:DETECTORS//2, -DETECTORS//2:DETECTORS//2]
    expected = np.zeros((2, DETECTORS, DETECTORS))
    for x, y, radius, material in PHANTOMS[name]:
        expected[material] += (col - x)**2 + (row - y)**2 <= radius**2
    if not np.array_equal(expected, truth):
        raise ValueError(f'raw truth does not match the design phantom {name}')


def _check_paths(name, paths, angles):
    bins = np.arange(-DETECTORS//2, DETECTORS//2)[:, None]
    sine = np.sin(np.deg2rad(angles))
    cosine = np.cos(np.deg2rad(angles))
    expected = np.zeros((2, DETECTORS, len(angles)))
    for x, y, radius, material in PHANTOMS[name]:
        residual = bins - (x*cosine - y*sine)
        expected[material] += 2*np.sqrt(np.maximum(radius**2 - residual**2, 0))
    if paths.shape != expected.shape or not np.allclose(paths, expected, rtol=1e-12, atol=1e-12):
        raise ValueError(f'analytic paths do not match the design phantom {name}')


def audit_regularization_study(run):
    run = Path(run)
    report = json.loads((run / 'manifest.json').read_text(encoding='utf-8'))
    schema = report.get('schema_version')
    if (report.get('scientific_status') != 'synthetic holdout benchmark' or schema not in (1, 2)
            or report.get('design_id', DESIGN_ID if schema == 1 else None) != DESIGN_ID):
        raise ValueError('unsupported regularization study design or schema')
    design_metadata = {'development_seeds': SEEDS['development'], 'holdout_seeds': SEEDS['holdout'],
                       'phantoms': PHANTOMS, 'true_coefficients_per_pixel': SPECTRA,
                       'calibration_pattern': CALIBRATION_PATTERN}
    for field, value in design_metadata.items():
        if report[field] != json.loads(json.dumps(value)):
            raise ValueError(f'{field} does not match {DESIGN_ID}')
    settings = set(product(SPECTRA, PHOTON_BUDGETS))
    fields = ('spectrum', 'photons_per_ray_total')
    selection = _index(report['selection'], fields, settings)
    summaries = _index(report['holdout_summaries'], (*fields, 'calibration_offset'),
                       set(product(SPECTRA, PHOTON_BUDGETS, CALIBRATION_OFFSETS)))
    trial_fields = (*fields, 'phantom', 'seed', 'calibration_offset')
    trials = {split: _index(report[f'{split}_trials'], trial_fields,
                           set(product(SPECTRA, PHOTON_BUDGETS, SPLIT_PHANTOMS[split], seeds, CALIBRATION_OFFSETS)))
              for split, seeds in SEEDS.items()}
    with (run / 'counts.npz').open('rb') as raw:
        if file_digest(raw, 'sha256').hexdigest() != report['data_sha256']:
            raise ValueError('raw counts checksum differs from the manifest')
        raw.seek(0)
        with np.load(raw, allow_pickle=False) as data:
            arrays = {key: data[key] for key in data.files}

    matrices = {name: np.asarray(values) for name, values in SPECTRA.items()}
    pattern = np.asarray(CALIBRATION_PATTERN)
    angles = arrays['angles_deg']
    if (angles.ndim != 1 or not 12 <= angles.size <= 360
            or not np.array_equal(angles, np.linspace(0, 180, angles.size, endpoint=False))):
        raise ValueError('raw angles do not match the supported uniform half-turn')
    expected_arrays = {'angles_deg'}
    for split, names in SPLIT_PHANTOMS.items():
        for name in names:
            _check_truth(name, arrays[f'{name}_truth'])
            paths_key = f'{name}_analytic_path_lengths'
            _check_paths(name, arrays[paths_key], angles)
            expected_arrays.update((f'{name}_truth', paths_key))
            for spectrum, photons in settings:
                key = f'{name}_{spectrum}_{photons}_counts'
                expected_arrays.add(key)
                values = arrays[key]
                incident = np.array([photons // 2, photons - photons // 2])
                bounds = np.stack([incident, photons - incident])[:, :, None, None]
                if (values.shape != (len(SEEDS[split]), 2, 2, DETECTORS, angles.size)
                        or values.dtype.kind not in 'iu' or np.any((values < 0) | (values > bounds))):
                    raise ValueError(f'invalid raw counts or incident budget for {key}')
    if set(arrays) != expected_arrays:
        raise ValueError('raw array membership does not match the study design')
    differences = []
    evaluated = defaultdict(int)
    outcomes = defaultdict(int)

    def check(actual, recorded):
        if actual is None or recorded is None:
            if actual != recorded:
                raise ValueError('independent run disagrees about whether a reconstruction succeeded')
        else:
            if np.shape(actual) != np.shape(recorded):
                raise ValueError('score shape differs from the independently computed score')
            np.testing.assert_allclose(actual, recorded, rtol=1e-9, atol=1e-11)
            differences.append(float(np.max(np.abs(np.asarray(actual) - recorded))))

    def check_result(result, recorded, budget):
        score, per_material, invalid, failure = result
        status = 'skipped' if failure == 'no valid development candidate' else ('failed' if failure else 'ok')
        if schema == 2 and recorded.get('status') != status:
            raise ValueError('explicit reconstruction status is inconsistent')
        if status == 'skipped':
            if recorded.get('reason') != failure:
                raise ValueError('missing reason for skipped reconstruction')
        elif recorded['photons_per_ray'] != budget.tolist() or recorded['invalid_rays'] != invalid:
            raise ValueError('a score records inconsistent photon budget or invalid ray counts')
        if status == 'failed' and (not recorded.get('error') or (schema == 2 and recorded.get('failure_kind') != failure)):
            raise ValueError('a failed reconstruction must record its verified failure category')
        check(score, recorded['rmse'])
        check(per_material, recorded.get('rmse_by_material') if status == 'skipped' and schema == 1
              else recorded['rmse_by_material'])
        outcomes[status] += 1
        return score

    selected = {}
    means = defaultdict(list)
    for split, seeds in SEEDS.items():
        for (spectrum, photons, name, seed, offset), row in trials[split].items():
            raw_counts = arrays[f'{name}_{spectrum}_{photons}_counts'][seeds.index(seed)]
            incident = np.array([photons // 2, photons - photons // 2])
            matrix = matrices[spectrum] * (1 + offset * pattern)
            truth = arrays[f'{name}_truth']
            if split == 'development':
                candidates = _index(row['candidates'], ('ridge_strength',), {(s,) for s in RIDGE_STRENGTHS})
                for (strength,), candidate in candidates.items():
                    value = check_result(_rmse(raw_counts[0], incident, matrix, strength, angles, truth), candidate, incident)
                    means[(spectrum, photons, strength)].append(value)
                    evaluated[split] += 1
            else:
                strength = selected[(spectrum, photons)]
                if row['selected_strength'] != strength:
                    raise ValueError('a holdout trial did not use the development selection')
                full = raw_counts.sum(axis=0)
                values = {
                    'band_1': _rmse(full[:1], np.array([photons]), matrix[:1], 0, angles, truth),
                    'band_2': _rmse(full[1:], np.array([photons]), matrix[1:], 0, angles, truth),
                    'two_bands': _rmse(raw_counts[0], incident, matrix, 0, angles, truth),
                    'selected_ridge': (None, None, 0, 'no valid development candidate') if strength is None
                    else _rmse(raw_counts[0], incident, matrix, strength, angles, truth),
                }
                if set(row['results']) != set(HOLDOUT_ARMS):
                    raise ValueError('holdout arms do not match the design')
                for arm, result in values.items():
                    photon_budget = np.array([photons]) if arm in ('band_1', 'band_2') else incident
                    value = check_result(result, row['results'][arm], photon_budget)
                    means[(spectrum, photons, offset, arm)].append(value)
                    evaluated[split] += 1

        if split == 'development':
            for (spectrum, photons), row in selection.items():
                scores = {}
                if set(row['development_mean_rmse']) != {str(s) for s in RIDGE_STRENGTHS}:
                    raise ValueError('development summary does not contain every fixed ridge strength')
                for strength in RIDGE_STRENGTHS:
                    values = means[(spectrum, photons, strength)]
                    scores[strength] = _mean(values)
                    check(scores[strength], row['development_mean_rmse'][str(strength)])
                best = min((strength for strength, value in scores.items() if value is not None),
                           key=lambda strength: (scores[strength], strength), default=None)
                if best != row['selected_strength']:
                    raise ValueError('the recorded strength was not selected by the development rule')
                singular = np.linalg.svd(matrices[spectrum], compute_uv=False)
                ratio_squared = (singular[-1] / singular[0]) ** 2
                gain = None if best is None else ratio_squared / (ratio_squared + best**2)
                check(gain, row['weak_mode_gain_for_exact_calibration'])
                selected[(spectrum, photons)] = best
            means.clear()

    for key, row in summaries.items():
        if set(row['mean_rmse']) != set(HOLDOUT_ARMS) or row['selected_strength'] != selected[key[:2]]:
            raise ValueError('holdout summary does not match its design and development selection')
        for arm, recorded in row['mean_rmse'].items():
            check(_mean(means[(*key, arm)]), recorded)
    return {'status': 'audit passed', 'design_id': DESIGN_ID, 'raw_counts_sha256': report['data_sha256'],
            'recomputed_scores': sum(evaluated.values()), 'scores_by_split': dict(evaluated),
            'outcomes': dict(outcomes), 'successful_reconstructions': outcomes.get('ok', 0),
            'max_absolute_rmse_difference': max(differences, default=None)}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run', type=Path, help='Study directory containing manifest.json and counts.npz.')
    try:
        result = audit_regularization_study(parser.parse_args().run)
    except (AssertionError, KeyError, OSError, TypeError, ValueError) as error:
        parser.exit(1, f'Audit failed: {error}\n')
    print(json.dumps(result, indent=2))
