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


def reconstruct_materials(attenuation, valid, angles_deg, coefficients_per_mm, detector_pitch_mm, *, ridge_strength=0.0):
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
    return np.maximum(maps, 0)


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
    maps = reconstruct_materials(attenuation, valid, angles, coefficients, pitch, ridge_strength=ridge_strength)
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
        'map_axes': ['material', 'row', 'column'],
        'pixel_pitch_mm': pitch,
        'projection_inverse': 'ridge' if ridge_strength else 'minimum norm',
        'ridge_strength_relative_to_largest_singular_value': ridge_strength,
        'method': 'Projection unmixing, ramp filtered backprojection, and nonnegative clipping.',
        'next_step': 'Compare maps against independent phantom geometry at a documented acquisition budget.',
    }
    arrays = dict(material_maps=maps, angles_deg=angles, wavelength_nm=wavelengths)
    return save_array_run(Path(root) / 'material_reconstruction', 'reconstruction.npz', arrays, report)
