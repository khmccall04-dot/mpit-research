"""Calibrate raw transmission sinograms with dark and open-beam references."""

from datetime import datetime, timezone
from hashlib import file_digest
import json
from pathlib import Path

import numpy as np

from run_archive import file_sha256, save_array_run


def _real_array(name, value):
    array = np.asarray(value)
    if array.dtype.kind not in 'iuf':
        raise ValueError(f'{name} must contain real numbers')
    return array


def calibrate_projections(sample, dark, open_beam, saturation_level):
    """Calibrate each ray. None selects an ideal detector without saturation."""
    sample = _real_array('sample', sample)
    dark = _real_array('dark', dark)
    open_beam = _real_array('open_beam', open_beam)
    if sample.ndim != 4 or 0 in sample.shape:
        raise ValueError('sample must have shape (band, repeat, detector, angle) with nonempty axes')
    bands, _, detectors, angles = sample.shape
    for name, reference in [('dark', dark), ('open_beam', open_beam)]:
        if (reference.ndim != 4 or reference.shape[0] != bands or reference.shape[1] == 0
                or reference.shape[2] != detectors or reference.shape[3] not in (1, angles)):
            raise ValueError(f'{name} must match sample bands and detectors with one or all angles')

    if saturation_level is None:
        saturated = np.zeros((bands, detectors, angles), dtype=bool)
    else:
        saturation_level = _real_array('saturation_level', saturation_level)
        if (saturation_level.shape != (bands,) or not np.isfinite(saturation_level).all()
                or np.any(saturation_level <= 0)):
            raise ValueError('saturation_level must contain one finite positive threshold per band')
        limits = saturation_level[:, None, None, None]
        saturated = (np.any(sample >= limits, axis=1) | np.any(dark >= limits, axis=1)
                     | np.any(open_beam >= limits, axis=1))

    with np.errstate(invalid='ignore', over='ignore', under='ignore', divide='ignore'):
        dark_mean = np.mean(dark, axis=1, dtype=np.float64)
        numerator = np.mean(sample, axis=1, dtype=np.float64) - dark_mean
        denominator = np.mean(open_beam, axis=1, dtype=np.float64) - dark_mean
        bad_reference = np.broadcast_to(~np.isfinite(denominator) | (denominator <= 0), numerator.shape)
        bad_sample = ~np.isfinite(numerator) | (numerator <= 0)
        valid = ~(saturated | bad_reference | bad_sample)
        transmission = np.full(numerator.shape, np.nan)
        np.divide(numerator, denominator, out=transmission, where=valid)
        invalid_ratio = valid & (~np.isfinite(transmission) | (transmission <= 0))
        valid &= ~invalid_ratio
        transmission[~valid] = np.nan
        attenuation = np.full(numerator.shape, np.nan)
        np.log(transmission, out=attenuation, where=valid)

    return {
        'transmission': transmission,
        'attenuation': -attenuation,
        'valid': valid,
        'saturated': saturated,
        'bad_reference': bad_reference,
        'bad_sample': bad_sample,
        'zero_signal': numerator == 0,
        'invalid_ratio': invalid_ratio,
        'above_open_beam': valid & (transmission > 1),
    }


def run_projection_calibration(input_path, root='runs'):
    """Read an NPZ scan bundle and save calibrated arrays with a provenance manifest."""
    input_path = Path(input_path).resolve()
    with input_path.open('rb') as raw:
        input_hash = file_digest(raw, 'sha256').hexdigest()
        raw.seek(0)
        loaded = np.load(raw, allow_pickle=False)
        if isinstance(loaded, np.ndarray):
            raise ValueError('scan must be an NPZ archive containing named arrays')
        with loaded as bundle:
            required = {'sample', 'dark', 'open_beam', 'angles_deg', 'wavelength_nm', 'saturation_level'}
            missing = required.difference(bundle.files)
            if missing:
                raise ValueError(f"scan is missing arrays: {', '.join(sorted(missing))}")
            sample, dark, open_beam = (bundle[name] for name in ('sample', 'dark', 'open_beam'))
            saturation_level = bundle['saturation_level']
            angles = _real_array('angles_deg', bundle['angles_deg'])
            wavelengths = _real_array('wavelength_nm', bundle['wavelength_nm'])

    calibrated = calibrate_projections(sample, dark, open_beam, saturation_level)
    if (angles.shape != (sample.shape[3],) or not np.isfinite(angles).all()
            or np.any((angles < 0) | (angles >= 360)) or np.unique(angles).size != angles.size):
        raise ValueError('angles_deg must match the angle axis with distinct finite angles in [0, 360)')
    if (wavelengths.shape != (sample.shape[0],) or not np.isfinite(wavelengths).all()
            or np.any(wavelengths <= 0) or np.unique(wavelengths).size != wavelengths.size):
        raise ValueError('wavelength_nm must contain one distinct finite positive wavelength per band')
    now = datetime.now(timezone.utc)
    report = {
        'schema_version': 1,
        'timestamp_utc': now.isoformat(),
        'input_file': str(input_path),
        'input_sha256': input_hash,
        'calibration_code_sha256': file_sha256(__file__),
        'numpy_version': np.__version__,
        'output_axes': ['band', 'detector', 'angle'],
        'wavelength_nm': wavelengths.tolist(),
        'angles_deg': angles.tolist(),
        'detectors': sample.shape[2],
        'saturation_level': saturation_level.tolist(),
        'repeat_counts': {'sample': sample.shape[1], 'dark': dark.shape[1], 'open_beam': open_beam.shape[1]},
        'mask_counts_per_band': {
            name: np.count_nonzero(mask, axis=(1, 2)).tolist()
            for name, mask in calibrated.items() if mask.dtype.kind == 'b'
        },
        'processing': 'Average repeats, calculate T = (sample - dark) / (open beam - dark), then -ln(T).',
        'status': 'projection preprocessing complete',
        'next_step': 'Review flagged rays and use independent material calibrations before reconstruction.',
    }

    arrays = dict(angles_deg=angles, wavelength_nm=wavelengths, **calibrated)
    return save_array_run(Path(root) / 'projection_calibration', 'calibration.npz', arrays, report,
                          checksum_key='calibration_data_sha256')
