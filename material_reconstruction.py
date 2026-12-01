"""Projection-domain material decomposition for narrow-band parallel-beam scans."""

from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from skimage.transform import iradon

from run_archive import file_sha256, save_array_run


def filtered_backprojection(projections, angles_deg, output_size, *, filter_name='ramp'):
    return np.stack([
        iradon(sinogram, theta=angles_deg, circle=True, filter_name=filter_name, output_size=output_size)
        for sinogram in projections
    ])


def reconstruct_materials(attenuation, valid, angles_deg, coefficients_per_mm, detector_pitch_mm, *,
                          ridge_strength=0.0, clip_negative=True):
    attenuation = np.asarray(attenuation, dtype=np.float64)
    valid = np.asarray(valid)
    angles = np.asarray(angles_deg, dtype=np.float64)
    coefficients = np.asarray(coefficients_per_mm, dtype=np.float64)
    if attenuation.ndim != 3 or attenuation.shape[0] not in (1, 2) or min(attenuation.shape[1:]) < 2:
        raise ValueError('attenuation must contain one or two bands and at least two detector bins and views')
    bands, detectors, views = attenuation.shape
    if valid.shape != attenuation.shape or valid.dtype.kind != 'b':
        raise ValueError('valid must be a boolean mask matching attenuation')
    if not valid.all() or not np.isfinite(attenuation).all():
        raise ValueError('filtered backprojection requires finite data for every ray; review the calibration masks')
    if angles.shape != (views,) or not np.isfinite(angles).all() or np.any((angles < 0) | (angles >= 180)):
        raise ValueError('angles_deg must describe one parallel-beam half-turn in [0, 180)')
    ordered = np.sort(angles)
    spacing = np.diff(np.r_[ordered, ordered[0] + 180])
    if not np.allclose(spacing, 180 / views, rtol=1e-5, atol=1e-7):
        raise ValueError('filtered backprojection requires evenly spaced angles across 180 degrees')
    if coefficients.shape != (bands, 2) or not np.isfinite(coefficients).all() or np.any(coefficients < 0):
        raise ValueError('provide a finite nonnegative attenuation coefficient per band and material')
    if not np.isfinite(detector_pitch_mm) or detector_pitch_mm <= 0:
        raise ValueError('detector_pitch_mm must be finite and positive')
    if np.linalg.matrix_rank(coefficients) != bands:
        raise ValueError('the attenuation calibration is rank deficient for the selected bands')
    if not np.isfinite(ridge_strength) or ridge_strength < 0 or (bands == 1 and ridge_strength != 0):
        raise ValueError('ridge strength must be finite and nonnegative, and positive values require two bands')

    if ridge_strength == 0:
        cutoff = np.finfo(coefficients.dtype).eps * max(coefficients.shape)
        inverse = np.linalg.pinv(coefficients, rcond=cutoff)
    else:
        # Divide by the largest singular value to make the ridge strength dimensionless.
        left, singular_values, right_transposed = np.linalg.svd(coefficients, full_matrices=False)
        scale = singular_values[0]
        normalized = singular_values / scale
        denominator = np.hypot(normalized, ridge_strength)
        gains = (normalized / denominator) / denominator / scale
        inverse = (right_transposed.T * gains) @ left.T

    # FBP expects path lengths in detector-bin units and returns a dimensionless material map.
    path_lengths_in_bins = np.einsum('mb,bda->mda', inverse, attenuation) / detector_pitch_mm
    maps = filtered_backprojection(path_lengths_in_bins, angles, detectors)
    if not np.isfinite(maps).all():
        raise ValueError('material reconstruction produced nonfinite values')
    return np.maximum(maps, 0) if clip_negative else maps


def calibration_diagnostics(coefficients, ridge_strength, *, nominal=None, relative_uncertainty=0.001):
    """Screen recovery under a stated relative operator-norm perturbation."""
    matrix = np.asarray(coefficients, dtype=np.float64)
    reference = matrix if nominal is None else np.asarray(nominal, dtype=np.float64)
    if reference.shape != matrix.shape or not np.isfinite(reference).all() or np.any(reference < 0):
        raise ValueError('nominal coefficients must match the working matrix in band and material order')
    if not np.isfinite(relative_uncertainty) or relative_uncertainty < 0:
        raise ValueError('relative calibration uncertainty must be finite and nonnegative')
    singular = np.linalg.svd(matrix, compute_uv=False)
    dual = matrix.shape[0] == 2
    ratio = singular[-1] / singular[0] if singular[0] else 0.0
    resolved = ratio > np.finfo(matrix.dtype).eps * max(matrix.shape)
    condition = float(1 / ratio) if dual and resolved else None
    amplification = condition * relative_uncertainty if condition is not None else None
    weak_gain = float(ratio**2 / (ratio**2 + ridge_strength**2)) if dual and resolved else None
    reference_sign = int(np.linalg.slogdet(reference)[0]) if dual else None
    working_sign = int(np.linalg.slogdet(matrix)[0]) if dual else None
    crossing = dual and reference_sign != 0 and working_sign != reference_sign
    if condition is None or amplification >= 1 or crossing:
        status = 'indeterminate'
    elif amplification >= .1 or weak_gain < .9:
        status = 'degraded'
    else:
        status = 'within stated screening tolerances'
    return {'singular_values': singular.tolist(), 'condition_number': condition,
            'relative_calibration_uncertainty': float(relative_uncertainty),
            'condition_times_uncertainty': amplification, 'weak_mode_gain': weak_gain,
            'nominal_determinant_sign': reference_sign, 'working_determinant_sign': working_sign,
            'crosses_nominal_orientation': bool(crossing), 'recovery_status': status}


def material_map_metrics(signed, clipped, truth=None, *, nominal=None):
    """Report integral bias and contrast against independently supplied truth where available."""
    weak_truth = None
    if truth is not None and nominal is not None and len(nominal) == 2:
        weak_direction = np.linalg.svd(nominal, full_matrices=False)[2][-1]
        weak_truth = weak_direction @ truth.reshape(2, -1)
        weak_truth -= np.mean(weak_truth)
    result = {}
    for name, maps in (('signed', signed), ('clipped', clipped)):
        metrics = {'total_material': maps.sum(axis=(1, 2)).tolist(),
                   'minimum': maps.min(axis=(1, 2)).tolist(), 'maximum': maps.max(axis=(1, 2)).tolist()}
        if truth is not None:
            foreground = truth > 0
            blank = ~foreground.any(axis=0)
            bias, leakage = [], []
            for predicted, target, region in zip(maps, truth, foreground, strict=True):
                bias.append(float(np.mean((predicted - target)[region])) if np.any(region) else None)
                leakage.append(float(np.mean(np.abs(predicted[blank]))) if np.any(blank) else None)
            expected = truth.sum(axis=(1, 2))
            metrics.update(region_bias=bias, background_mean_absolute_leakage=leakage,
                           truth_total_material=expected.tolist(),
                           total_material_error=(maps.sum(axis=(1, 2)) - expected).tolist())
            if weak_truth is not None and np.dot(weak_truth, weak_truth) > 0:
                projected = weak_direction @ maps.reshape(2, -1)
                metrics['weak_contrast_fraction'] = float(np.dot(projected, weak_truth) / np.dot(weak_truth, weak_truth))
        result[name] = metrics
    return result


def reconstruction_errors(maps, truth):
    """Report whole-map and material-region RMSE with independent truth masks."""
    squared = (maps - truth)**2
    foreground = truth > 0
    return {'rmse': float(np.sqrt(squared.mean())),
            'rmse_by_material': np.sqrt(squared.mean(axis=(1, 2))).tolist(),
            'region_rmse_by_material': [float(np.sqrt(err[mask].mean())) if mask.any() else None
                                        for err, mask in zip(squared, foreground, strict=True)]}


def run_material_reconstruction(scan_path, material_path, root='runs', *, ridge_strength=0.0):
    scan_path = Path(scan_path).resolve()
    material_path = Path(material_path).resolve()
    scan_hash = file_sha256(scan_path)
    calibration_bytes = material_path.read_bytes()
    calibration = json.loads(calibration_bytes)
    required = {'geometry', 'materials', 'wavelength_nm', 'attenuation_per_mm', 'detector_pitch_mm', 'source'}
    if not isinstance(calibration, dict) or not required.issubset(calibration):
        raise ValueError(f"material JSON must contain {', '.join(sorted(required))}")
    if calibration['geometry'] != 'centered_parallel_beam':
        raise ValueError('material JSON must specify geometry centered_parallel_beam')
    if not isinstance(calibration['source'], str) or not calibration['source'].strip():
        raise ValueError('material JSON must identify the source of the attenuation coefficients')
    materials = calibration['materials']
    if (not isinstance(materials, list) or len(materials) != 2
            or not all(isinstance(name, str) and name.strip() for name in materials)
            or materials[0] == materials[1]):
        raise ValueError('provide two distinct material names')

    loaded = np.load(scan_path, allow_pickle=False)
    if isinstance(loaded, np.ndarray):
        raise ValueError('scan must be the named NPZ output from projection calibration')
    with loaded as scan:
        required = {'attenuation', 'valid', 'angles_deg', 'wavelength_nm'}
        if not required.issubset(scan.files):
            raise ValueError('scan is missing calibrated attenuation, mask, angles, or wavelengths')
        attenuation, valid, angles, wavelengths = (scan[name] for name in ('attenuation', 'valid', 'angles_deg', 'wavelength_nm'))
    if (wavelengths.ndim != 1 or attenuation.ndim != 3 or wavelengths.size != attenuation.shape[0]
            or wavelengths.dtype.kind not in 'iuf' or not np.isfinite(wavelengths).all()
            or np.any(wavelengths <= 0) or np.unique(wavelengths).size != wavelengths.size
            or not np.array_equal(wavelengths, np.asarray(calibration['wavelength_nm']))):
        raise ValueError('material calibration wavelengths must match the scan bands in order')

    pitch = calibration['detector_pitch_mm']
    if type(pitch) not in (int, float):
        raise ValueError('detector_pitch_mm must be a number')
    coefficients = np.asarray(calibration['attenuation_per_mm'], dtype=np.float64)
    uncertainty = calibration.get('relative_calibration_uncertainty', 0.001)
    if type(uncertainty) not in (int, float):
        raise ValueError('relative_calibration_uncertainty must be a number')
    signed = reconstruct_materials(attenuation, valid, angles, coefficients, pitch, ridge_strength=ridge_strength,
                                   clip_negative=False)
    maps = np.maximum(signed, 0)
    diagnostics = calibration_diagnostics(coefficients, ridge_strength,
                                          nominal=calibration.get('nominal_attenuation_per_mm'),
                                          relative_uncertainty=uncertainty)
    report = {
        'schema_version': 1,
        'timestamp_utc': datetime.now(timezone.utc).isoformat(),
        'scan_file': str(scan_path),
        'scan_sha256': scan_hash,
        'material_calibration_file': str(material_path),
        'material_calibration_sha256': sha256(calibration_bytes).hexdigest(),
        'material_calibration': calibration,
        'reconstruction_code_sha256': file_sha256(__file__),
        'rank': int(np.linalg.matrix_rank(coefficients)),
        'condition_number': float(np.linalg.cond(coefficients)) if coefficients.shape[0] == 2 else None,
        'calibration_diagnostics': diagnostics,
        'uncertainty_basis': ('supplied relative operator-norm bound' if 'relative_calibration_uncertainty' in calibration
                              else 'illustrative 0.1% relative operator-norm screen'),
        'material_map_metrics': material_map_metrics(signed, maps),
        'map_axes': ['material', 'row', 'column'],
        'pixel_pitch_mm': pitch,
        'projection_inverse': 'ridge' if ridge_strength else 'minimum norm',
        'ridge_strength_relative_to_largest_singular_value': ridge_strength,
        'method': 'Projection unmixing, ramp filtered backprojection, and nonnegative clipping.',
        'next_step': 'Compare maps against independent phantom geometry at a documented acquisition budget.',
    }
    arrays = dict(material_maps=maps, signed_material_maps=signed, angles_deg=angles, wavelength_nm=wavelengths)
    return save_array_run(Path(root) / 'material_reconstruction', 'reconstruction.npz', arrays, report)
