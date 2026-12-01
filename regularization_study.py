"""Select ridge strength on development phantoms and evaluate on held-out phantoms."""

from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import skimage

from run_archive import file_sha256, save_array_run
from regularization_design import (CALIBRATION_OFFSETS, CALIBRATION_PATTERN, DESIGN_ID, DEVELOPMENT_SEEDS,
                                   HOLDOUT_SEEDS, PHANTOMS, PHOTON_BUDGETS, RIDGE_STRENGTHS, SPECTRA)
from spectral_sweep import calibrated_acquisition_arms, score_acquisition_arm


def _mean_error(records):
    errors = [row['rmse'] for row in records]
    return None if None in errors else float(np.mean(errors))


def _trials(phantoms, names, seeds, coefficients, split, spectrum_index, budget_index, arrays, key):
    allocations = np.stack([split, split.sum() - split])
    for name in names:
        paths, truth = phantoms[name]
        probability = np.exp(-np.einsum('bm,mda->bda', coefficients, paths))
        phantom_index = list(PHANTOMS).index(name)
        draws = np.stack([
            np.random.default_rng(np.random.SeedSequence([seed, spectrum_index, budget_index, phantom_index]))
            .binomial(allocations[:, :, None, None], probability)
            for seed in seeds
        ]).astype(np.int32)
        arrays[f'{name}_{key}_counts'] = draws
        for seed, counts in zip(seeds, draws, strict=True):
            arms = {arm: (bands, budget, calibrated) for arm, bands, budget, calibrated
                    in calibrated_acquisition_arms(counts, split)}
            yield name, seed, truth, arms


def run_regularization_study(angles, phantoms, separated_coefficients, root='runs'):
    if set(phantoms) != set(PHANTOMS) or not np.array_equal(separated_coefficients, SPECTRA['well_separated']):
        raise ValueError(f'inputs differ from design {DESIGN_ID}')
    spectra = {name: np.asarray(matrix) for name, matrix in SPECTRA.items()}
    pattern = np.asarray(CALIBRATION_PATTERN)
    arrays = {'angles_deg': angles}
    selection = []
    development = []
    holdout = []
    summaries = []
    for name, (paths, truth) in phantoms.items():
        arrays[f'{name}_analytic_path_lengths'] = paths
        arrays[f'{name}_truth'] = truth

    for spectrum_index, (spectrum, coefficients) in enumerate(spectra.items()):
        singular_values = np.linalg.svd(coefficients, compute_uv=False)
        weak_ratio = singular_values[-1] / singular_values[0]
        for budget_index, total in enumerate(PHOTON_BUDGETS):
            split = np.array([total // 2, total - total // 2])
            calibration_matrices = {offset: coefficients * (1 + offset * pattern)
                                    for offset in CALIBRATION_OFFSETS}
            candidate_errors = {strength: [] for strength in RIDGE_STRENGTHS}
            heldout_by_offset = {offset: [] for offset in CALIBRATION_OFFSETS}
            context = {'spectrum': spectrum, 'photons_per_ray_total': total}
            key = f'{spectrum}_{total}'
            training = _trials(phantoms, ('development_1', 'development_2'), DEVELOPMENT_SEEDS,
                               coefficients, split, spectrum_index, budget_index, arrays, key)
            for name, seed, truth, arms in training:
                _, dual_budget, dual_data = arms['two_bands']
                for offset, estimated in calibration_matrices.items():
                    candidates = []
                    for strength in RIDGE_STRENGTHS:
                        score = score_acquisition_arm(dual_data, dual_budget, angles, estimated, truth,
                                                      ridge_strength=strength, nominal=coefficients,
                                                      relative_uncertainty=max(.001, abs(offset)))
                        candidate_errors[strength].append(score)
                        candidates.append(dict(score, ridge_strength=strength))
                    development.append(dict(context, phantom=name, seed=seed, calibration_offset=offset,
                                            candidates=candidates))

            scores = {strength: _mean_error(records) for strength, records in candidate_errors.items()}
            selected = min((strength for strength, value in scores.items() if value is not None),
                           key=lambda strength: (scores[strength], strength), default=None)
            gain = None if selected is None else float(weak_ratio ** 2 / (weak_ratio ** 2 + selected ** 2))
            selection.append(dict(context, development_mean_rmse=scores, selected_strength=selected,
                                  weak_mode_gain_for_exact_calibration=gain))

            evaluation = _trials(phantoms, ('holdout_1', 'holdout_2'), HOLDOUT_SEEDS,
                                 coefficients, split, spectrum_index, budget_index, arrays, key)
            for name, seed, truth, arms in evaluation:
                _, dual_budget, dual_data = arms['two_bands']
                for offset, estimated in calibration_matrices.items():
                    tested = {arm: score_acquisition_arm(calibrated, budget, angles, estimated[bands], truth,
                                                        nominal=coefficients[bands],
                                                        relative_uncertainty=max(.001, abs(offset)))
                              for arm, (bands, budget, calibrated) in arms.items()}
                    ridge = None if selected is None else score_acquisition_arm(
                        dual_data, dual_budget, angles, estimated, truth, ridge_strength=selected,
                        nominal=coefficients, relative_uncertainty=max(.001, abs(offset)))
                    tested['selected_ridge'] = ridge or {
                        'rmse': None, 'rmse_by_material': None, 'status': 'skipped',
                        'reason': 'no valid development candidate'}
                    heldout_by_offset[offset].append(tested)
                    holdout.append(dict(context, phantom=name, seed=seed, calibration_offset=offset,
                                        selected_strength=selected, results=tested))

            for offset, rows in heldout_by_offset.items():
                means = {arm: _mean_error([row[arm] for row in rows]) for arm in rows[0]}
                summaries.append({'spectrum': spectrum, 'photons_per_ray_total': total,
                                  'calibration_offset': offset, 'selected_strength': selected, 'mean_rmse': means})

    report = {
        'schema_version': 2,
        'design_id': DESIGN_ID,
        'timestamp_utc': datetime.now(timezone.utc).isoformat(),
        'scientific_status': 'synthetic holdout benchmark',
        'phantoms': PHANTOMS,
        'development_seeds': DEVELOPMENT_SEEDS,
        'holdout_seeds': HOLDOUT_SEEDS,
        'true_coefficients_per_pixel': {name: matrix.tolist() for name, matrix in spectra.items()},
        'calibration_pattern': pattern.tolist(),
        'ridge_definition': 'The absolute penalty parameter is the listed strength times the largest singular value.',
        'selection_rule': 'Minimize development mean dual-band map RMSE per spectrum and photon budget across all offsets. Select the lower strength on a tie.',
        'counts_axes': ['replicate', 'partition', 'band', 'detector', 'angle'],
        'count_pairing': 'Use partition 0 for the split budget and the sum of both partitions for each full-budget single band.',
        'photon_model': 'fixed',
        'incident_count_kind': 'realized fixed count',
        'detector_mode': 'ideal without saturation',
        'software': {'numpy': np.__version__, 'scikit_image': skimage.__version__},
        'code_sha256': {name: file_sha256(Path(__file__).with_name(name)) for name in (
            'mpit.py', 'spectral_sweep.py', 'regularization_study.py', 'regularization_design.py',
            'material_reconstruction.py', 'projection_calibration.py', 'run_archive.py')},
        'selection': selection,
        'holdout_summaries': summaries,
        'development_trials': development,
        'holdout_trials': holdout,
        'next_step': 'Measure the spectral response of the actual material batches, then test frozen settings on paired experimental scans.',
    }
    return save_array_run(Path(root) / 'regularization_study', 'counts.npz', arrays, report)
