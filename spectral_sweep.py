"""Paired synthetic comparison of each band alone versus a split photon budget."""

from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import skimage

from material_reconstruction import calibration_diagnostics, material_map_metrics, reconstruct_materials, reconstruction_errors
from projection_calibration import calibrate_projections
from run_archive import file_sha256, save_array_run


PHOTON_BUDGETS = (500, 2000, 20000)
CALIBRATION_OFFSETS = (-0.05, 0.0, 0.05)
REPLICATES = 8
CALIBRATION_PATTERN = np.array([[1, -1], [-1, 1]])
NEAR_PARALLEL = np.array([[0.045, 0.015], [0.047, 0.017]])
PHOTON_MODELS = ('fixed', 'poisson')


def draw_partition_counts(rng, allocations, probability, photon_model):
    if photon_model == 'fixed':
        return rng.binomial(allocations[:, :, None, None], probability)
    if photon_model == 'poisson':
        return rng.poisson(allocations[:, :, None, None] * probability)
    raise ValueError(f'unknown photon model {photon_model!r}')


def calibrated_acquisition_arms(counts, budgets, *, photon_model='fixed', saturation_level=None):
    """Use the same photon draws in each split arm and its corresponding full arm."""
    masks = {'band_1': slice(0, 1), 'band_2': slice(1, 2), 'two_bands': slice(None)}
    full_counts = counts.sum(axis=0)
    total = int(budgets.sum())
    if photon_model not in PHOTON_MODELS or np.any(counts < 0):
        raise ValueError('unsupported photon model or negative counts')
    if photon_model == 'fixed' and np.any(counts > np.stack([budgets, total - budgets])[:, :, None, None]):
        raise ValueError('detected counts exceed the realized incident counts')
    for name, rows in masks.items():
        dual = name == 'two_bands'
        observed = counts[0] if dual else full_counts[rows]
        photons = budgets if dual else np.array([total])
        open_beam = np.broadcast_to(photons[:, None, None, None], (photons.size, 1, observed.shape[1], 1))
        thresholds = None if saturation_level is None else np.full(photons.size, saturation_level)
        calibrated = calibrate_projections(observed[:, None], np.zeros_like(open_beam), open_beam, thresholds)
        yield name, rows, photons, calibrated


def score_acquisition_arm(calibrated, photons, angles, coefficients, truth, *, ridge_strength=0.0,
                          nominal=None, relative_uncertainty=0.001):
    invalid_rays = int(np.count_nonzero(~calibrated['valid']))
    record = {'photons_per_ray': photons.tolist(), 'invalid_rays': invalid_rays,
              'zero_signal_rays': int(np.count_nonzero(calibrated['zero_signal'])),
              'saturated_rays': int(np.count_nonzero(calibrated['saturated'])),
              'above_open_beam_rays': int(np.count_nonzero(calibrated['above_open_beam'])),
              'calibration_diagnostics': calibration_diagnostics(coefficients, ridge_strength, nominal=nominal,
                                                                  relative_uncertainty=relative_uncertainty)}
    try:
        signed = reconstruct_materials(calibrated['attenuation'], calibrated['valid'], angles, coefficients, 1.0,
                                       ridge_strength=ridge_strength, clip_negative=False)
    except ValueError as error:
        failure = 'invalid rays' if invalid_rays else ('rank deficient' if 'rank deficient' in str(error)
                                                        else 'nonfinite reconstruction')
        record.update(rmse=None, rmse_by_material=None, status='failed', failure_kind=failure, error=str(error))
    else:
        maps = np.maximum(signed, 0)
        record.update(status='ok', **reconstruction_errors(maps, truth),
                      material_map_metrics=material_map_metrics(signed, maps, truth,
                                                               nominal=coefficients if nominal is None else nominal))
    return record


def compare_bands(counts, budgets, angles, estimates, truth, *, nominal=None, relative_uncertainty=0.001,
                  photon_model='fixed', saturation_level=None):
    return {
        name: score_acquisition_arm(calibrated, photons, angles, estimates[rows], truth,
                                    nominal=None if nominal is None else nominal[rows],
                                    relative_uncertainty=relative_uncertainty)
        for name, rows, photons, calibrated in calibrated_acquisition_arms(
            counts, budgets, photon_model=photon_model, saturation_level=saturation_level)
    }


def run_spectral_sweep(angles, path_lengths, truth, separated_coefficients, seed=42, root='runs', *,
                       photon_model='fixed', saturation_level=None):
    if photon_model not in PHOTON_MODELS:
        raise ValueError(f'unknown photon model {photon_model!r}')
    if saturation_level is not None and (not np.isfinite(saturation_level) or saturation_level <= 0):
        raise ValueError('detector saturation threshold must be finite and positive')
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
                draws[index, budget_index, trial] = draw_partition_counts(rng, allocations, probability, photon_model)
            for offset in CALIBRATION_OFFSETS:
                estimates = coefficients * (1 + offset * CALIBRATION_PATTERN)
                arms = [compare_bands(draw, split, angles, estimates, truth, nominal=coefficients,
                                      relative_uncertainty=max(.001, abs(offset)), photon_model=photon_model,
                                      saturation_level=saturation_level)
                        for draw in draws[index, budget_index]]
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
        'photon_model': photon_model,
        'incident_count_kind': 'realized fixed count' if photon_model == 'fixed' else 'expected mean',
        'detector_saturation_level': saturation_level,
        'detector_mode': 'ideal without saturation' if saturation_level is None else 'finite saturation threshold',
        'angle_count': len(angles),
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
