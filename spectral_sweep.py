"""Paired synthetic comparison of each band alone versus a split photon budget."""

from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import skimage

from material_reconstruction import reconstruct_materials
from projection_calibration import calibrate_projections
from run_archive import file_sha256, save_array_run


PHOTON_BUDGETS = (500, 2000, 20000)
CALIBRATION_OFFSETS = (-0.05, 0.0, 0.05)
REPLICATES = 8
CALIBRATION_PATTERN = np.array([[1, -1], [-1, 1]])
NEAR_PARALLEL = np.array([[0.045, 0.015], [0.047, 0.017]])


def calibrated_acquisition_arms(counts, budgets):
    """Use the same photon draws in each split arm and its corresponding full arm."""
    masks = {'band_1': slice(0, 1), 'band_2': slice(1, 2), 'two_bands': slice(None)}
    full_counts = counts.sum(axis=0)
    total = int(budgets.sum())
    for name, rows in masks.items():
        dual = name == 'two_bands'
        observed = counts[0] if dual else full_counts[rows]
        photons = budgets if dual else np.array([total])
        open_beam = np.broadcast_to(photons[:, None, None, None], (photons.size, 1, observed.shape[1], 1))
        calibrated = calibrate_projections(observed[:, None], np.zeros_like(open_beam), open_beam, photons + 1)
        yield name, rows, photons, calibrated


def score_acquisition_arm(calibrated, photons, angles, coefficients, truth, *, ridge_strength=0.0):
    invalid_rays = int(np.count_nonzero(~calibrated['valid']))
    record = {'photons_per_ray': photons.tolist(), 'invalid_rays': invalid_rays}
    try:
        maps = reconstruct_materials(calibrated['attenuation'], calibrated['valid'], angles, coefficients, 1.0,
                                     ridge_strength=ridge_strength)
    except ValueError as error:
        record.update(rmse=None, rmse_by_material=None, error=str(error))
    else:
        squared_error = (maps - truth) ** 2
        record.update(rmse=float(np.sqrt(squared_error.mean())),
                      rmse_by_material=np.sqrt(squared_error.mean(axis=(1, 2))).tolist())
    return record


def compare_bands(counts, budgets, angles, estimates, truth):
    return {
        name: score_acquisition_arm(calibrated, photons, angles, estimates[rows], truth)
        for name, rows, photons, calibrated in calibrated_acquisition_arms(counts, budgets)
    }


def run_spectral_sweep(angles, path_lengths, truth, separated_coefficients, seed=42, root='runs'):
    spectra = {'well_separated': separated_coefficients, 'near_parallel': NEAR_PARALLEL}
    seeds = [seed + index for index in range(REPLICATES)]
    draws = np.empty((len(spectra), len(PHOTON_BUDGETS), REPLICATES, 2, 2, *path_lengths.shape[1:]), dtype=np.int32)
    records = []
    summaries = []
    for index, (spectrum, coefficients) in enumerate(spectra.items()):
        probability = np.exp(-np.einsum('bm,mda->bda', coefficients, path_lengths))
        for budget_index, total in enumerate(PHOTON_BUDGETS):
            split = np.array([total // 2, total - total // 2])
            allocations = np.stack([split, total - split])
            for trial, trial_seed in enumerate(seeds):
                # A separate seed stream for each spectrum and budget, paired across acquisition arms.
                rng = np.random.default_rng(np.random.SeedSequence([trial_seed, index, budget_index]))
                draws[index, budget_index, trial] = rng.binomial(allocations[:, :, None, None], probability)
            for offset in CALIBRATION_OFFSETS:
                estimates = coefficients * (1 + offset * CALIBRATION_PATTERN)
                arms = [compare_bands(draw, split, angles, estimates, truth) for draw in draws[index, budget_index]]
                scenario = {
                    'spectrum': spectrum,
                    'photons_per_ray_total': total,
                    'calibration_offset': offset,
                    'calibration_condition_number': float(np.linalg.cond(estimates)),
                    'estimated_coefficients_per_pixel': estimates.tolist(),
                }
                records.extend(dict(scenario, seed=trial_seed, results=trial_arms)
                               for trial_seed, trial_arms in zip(seeds, arms, strict=True))
                means = {}
                for name in arms[0]:
                    errors = [trial_arms[name]['rmse'] for trial_arms in arms]
                    means[name] = None if None in errors else float(np.mean(errors))
                delta = None if None in means.values() else means['two_bands'] - min(means['band_1'], means['band_2'])
                summaries.append(dict(scenario, mean_rmse=means, two_band_rmse_minus_best_single=delta))

    report = {
        'schema_version': 1,
        'timestamp_utc': datetime.now(timezone.utc).isoformat(),
        'scientific_status': 'synthetic sensitivity benchmark',
        'spectrum_order': list(spectra),
        'true_coefficients_per_pixel': {name: matrix.tolist() for name, matrix in spectra.items()},
        'photon_budgets': list(PHOTON_BUDGETS),
        'calibration_offsets': list(CALIBRATION_OFFSETS),
        'calibration_pattern': CALIBRATION_PATTERN.tolist(),
        'seeds': seeds,
        'counts_axes': ['spectrum', 'budget', 'replicate', 'partition', 'band', 'detector', 'angle'],
        'partition_definition': 'Partition 0 is the two-band split. Sum partitions 0 and 1 for each full-budget single band.',
        'fixed_geometry': '64-bin analytic circular inclusions, 180-degree uniformly sampled parallel beam.',
        'metric': 'RMSE of material maps against the synthetic pixel masks. Null metrics retain unsuccessful reconstructions.',
        'software': {'numpy': np.__version__, 'scikit_image': skimage.__version__},
        'code_sha256': {name: file_sha256(Path(__file__).with_name(name)) for name in (
            'mpit.py', 'spectral_sweep.py', 'material_reconstruction.py', 'projection_calibration.py')},
        'summaries': summaries,
        'trials': records,
        'next_step': 'Use independently calibrated material coefficients and matched-budget experimental projections.',
    }
    data = dict(raw_partition_counts=draws, angles_deg=angles, truth=truth, analytic_path_lengths=path_lengths)
    return save_array_run(Path(root) / 'spectral_sweep', 'counts.npz', data, report)
