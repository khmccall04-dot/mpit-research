"""Compare native FBP and iterative material recovery on identical archived noisy flats."""

import argparse
from datetime import datetime, timezone
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.ndimage import binary_erosion

from flat_field_benchmark import SCHEDULES, SLOTS, paired_summary, read_archive
from iterative_material_reconstruction import parallel_projector, reconstruct_iterative, reference_precision
from material_reconstruction import reconstruct_materials, reconstruction_errors
from reference_exposure_study import ARMS, calibrated_readings, flat_weights
from run_archive import file_sha256, save_array_run


METHODS = ('fbp', 'nn_fista', 'covariance_fista')
PENALTIES = {500: (.04, .01), 2000: (.01, .002), 20000: (.002, 0.0)}
ITERATIONS = 40


def selected_case(setting):
    return ((setting['case'] == 'nominal' and setting['log_drift_bound'] == .08)
            or (setting['case'] == 'nominal' and setting['open_rate'] == 20000 and setting['log_drift_bound'] == .16)
            or (setting['open_rate'] == 500 and setting['log_drift_bound'] == .08 and setting['case'] in
                ('high_overhead_and_read_noise', 'half_band_2_rate', 'near_parallel')))


def map_metrics(maps, truth, interior):
    squared = (maps-truth)**2
    return dict(reconstruction_errors(maps, truth),
                interior_rmse_by_material=[float(np.sqrt(error[mask].mean())) for error, mask in zip(squared, interior, strict=True)],
                total_material_bias_percent=((maps.sum(axis=(1, 2))/truth.sum(axis=(1, 2))-1)*100).tolist())


def run_solver_benchmark(run, root='runs'):
    manifest, raw = read_archive(run)
    angles, truth = raw['angles_deg'], raw['truth']
    detectors = truth.shape[-1]
    projector = parallel_projector(detectors, angles)
    rng = np.random.default_rng(37)
    x, y = rng.standard_normal(projector.shape[1]), rng.standard_normal(projector.shape[0])
    lhs, rhs = (projector @ x) @ y, x @ (projector.T @ y)
    adjoint_error = abs(lhs-rhs)/max(abs(lhs), abs(rhs), 1.0)
    if adjoint_error > 1e-12:
        raise RuntimeError('projector adjoint check failed')
    foreground = np.array([[binary_erosion(image > 0, structure=np.ones((3, 3))) for image in maps] for maps in truth])
    selected = [(i, row) for i, row in enumerate(manifest['scenarios']) if selected_case(row['setting'])]
    phantoms, seeds = manifest['phantoms'], manifest['seeds']
    outputs = np.full((len(selected), len(SCHEDULES), len(ARMS), len(phantoms), len(seeds), len(METHODS), 2,
                       detectors, detectors), np.nan, dtype=np.float64)
    scenarios = []
    for case_index, (source_index, source) in enumerate(selected):
        setting = source['setting']
        coefficients = np.array(manifest['spectra'][setting['spectrum']])
        unweighted, cov_penalty = PENALTIES[setting['open_rate']]
        block = {'setting': setting, 'source_scenario_index': source_index, 'arms': {}}
        for ci, cadence in enumerate(SCHEDULES):
            estimator = 'pool' if cadence == 'shared' else 'interpolate'
            block['arms'][cadence] = {}
            for ai, (arm, bands) in enumerate(ARMS.items()):
                matrix = coefficients[list(bands)]
                plan = source['plans'][cadence][arm]
                weights = flat_weights(plan, estimator)
                trials = []
                for pi, phantom in enumerate(phantoms):
                    for si, seed in enumerate(seeds):
                        key = (source_index, pi, si, SLOTS[arm])
                        sample, flat = (raw[f'{name}_{cadence}'][key] for name in ('sample', 'flat'))
                        data = calibrated_readings(sample, flat, plan, cadence, estimator=estimator)
                        valid, attenuation = data['valid'], data['attenuation']
                        record = {'phantom': phantom, 'seed': seed}
                        for mi, method in enumerate(METHODS):
                            started = perf_counter()
                            try:
                                if method == 'fbp':
                                    maps = reconstruct_materials(attenuation, valid, angles, matrix, 1.0)
                                else:
                                    precision = (reference_precision(sample, flat, valid, weights, setting['read_noise_e'])
                                                 if method == 'covariance_fista' else None)
                                    maps = reconstruct_iterative(attenuation, valid, matrix, projector, penalty=(
                                        cov_penalty if precision is not None else unweighted), iterations=ITERATIONS, precision=precision)
                            except (ValueError, RuntimeError) as error:
                                score = {'status': 'failed', 'error': str(error)}
                            else:
                                outputs[case_index, ci, ai, pi, si, mi] = maps
                                score = dict(map_metrics(maps, truth[pi], foreground[pi]), status='ok')
                                if method == 'fbp':
                                    archived = source['trials'][pi*len(seeds)+si]['results'][cadence][arm]
                                    np.testing.assert_allclose(score['rmse'], archived['rmse'], rtol=0, atol=1e-12)
                            record[method] = dict(score, invalid_rays=int(np.count_nonzero(~valid)),
                                                  wall_ms=(perf_counter()-started)*1000)
                        trials.append(record)
                block['arms'][cadence][arm] = {'trials': trials,
                    'summary': {method: paired_summary(trials, 'fbp', method) for method in METHODS[1:]}}
        scenarios.append(block)
    report = {
        'schema_version': 1, 'timestamp_utc': datetime.now(timezone.utc).isoformat(), 'adjoint_relative_error': adjoint_error,
        'source_data_sha256': manifest['data_sha256'], 'source_manifest_sha256': file_sha256(Path(run)/'manifest.json'),
        'basis': 'Gemini v017 frozen unweighted and PWLS penalties by nominal rate, transferred without tuning. '
                 'The native covariance arm uses the PWLS penalty with a mean-diagonal normalized precision.',
        'covariance': 'Delta-method shot and read variances with cross-view covariance from reused flats. '
                      'This approximate model excludes systematic drift bias.',
        'iterations': ITERATIONS, 'penalties': PENALTIES, 'cadences': SCHEDULES, 'arms': list(ARMS), 'methods': METHODS,
        'phantoms': phantoms, 'seeds': seeds, 'scenarios': scenarios,
        'science': 'Synthetic replay of fixed v0.1.7 noisy-flat readings. Single-band methods use the same '
                   'nonnegative/smoothness constraints as dual-band methods when comparing the iterative arms.',
        'code_sha256': {name: file_sha256(Path(__file__).with_name(name)) for name in (
            'noisy_flat_solver_benchmark.py', 'iterative_material_reconstruction.py', 'flat_field_benchmark.py',
            'material_reconstruction.py', 'reference_exposure_study.py')},
    }
    return save_array_run(Path(root)/'noisy_flat_solver_benchmark', 'maps.npz',
                          dict(maps=outputs, truth=truth, interior=foreground, angles_deg=angles), report)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run', type=Path)
    path, report = run_solver_benchmark(parser.parse_args().run)
    print(path)
    print(f"Ran {len(report['scenarios'])} cases with {len(report['methods'])} methods")
