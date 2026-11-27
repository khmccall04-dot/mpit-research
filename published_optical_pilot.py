"""Replay the documented single-band FBP baseline from a public optical CT archive."""

from datetime import datetime, timezone
from hashlib import file_digest, sha256
from io import BytesIO
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import skimage

from material_reconstruction import filtered_backprojection
from run_archive import file_sha256, save_array_run


ZIP_MD5 = '029dfd04c3c1153b83367439b10fac45'
SCANS = {'scan_36': 'software/data/bear_29_04_26.csv', 'scan_90': 'software/data/bear90_29_04_26.csv'}


def run_published_optical_pilot(archive_path, root='runs'):
    archive_path = Path(archive_path).resolve()
    with archive_path.open('rb') as source:
        if file_digest(source, 'md5').hexdigest() != ZIP_MD5:
            raise ValueError('ZIP checksum differs from the published Zenodo v2.3 record')
        source.seek(0)
        source_hash = file_digest(source, 'sha256').hexdigest()
        source.seek(0)
        arrays = {}
        scans = {}
        with ZipFile(source) as archive:
            for label, member in SCANS.items():
                raw = archive.read(member)
                sinogram = np.loadtxt(BytesIO(raw), delimiter=',')
                if sinogram.ndim != 2 or not np.isfinite(sinogram).all():
                    raise ValueError(f'{member} does not contain a finite two-dimensional sinogram')
                detectors, views = sinogram.shape
                angles = np.linspace(0, 180, views, endpoint=False)
                image = filtered_backprojection(sinogram[None], angles, detectors, filter_name='hamming')[0]
                scans[label] = {
                    'source_member': member,
                    'source_sha256': sha256(raw).hexdigest(),
                    'detectors': detectors,
                    'views': views,
                    'input_range': [float(sinogram.min()), float(sinogram.max())],
                    'reconstruction_range': [float(image.min()), float(image.max())],
                }
                arrays.update({f'{label}_sinogram': sinogram, f'{label}_angles_deg': angles, f'{label}_image': image})

    report = {
        'schema_version': 1,
        'timestamp_utc': datetime.now(timezone.utc).isoformat(),
        'source': 'Rodríguez-Dueñas and Bernal-Muñoz, Modular low-cost optical CT platform, Zenodo v2.3',
        'doi': '10.5281/zenodo.23484086',
        'source_filename': archive_path.name,
        'source_archive_md5': ZIP_MD5,
        'source_archive_sha256': source_hash,
        'software': {'numpy': np.__version__, 'scikit_image': skimage.__version__},
        'code_sha256': {name: file_sha256(Path(__file__).with_name(name)) for name in (
            'published_optical_pilot.py', 'material_reconstruction.py')},
        'scans': scans,
        'method': 'Documented baseline: Hamming-filtered backprojection on the recorded signal, with nominal uniform views.',
        'scientific_status': 'Measured one-band optical reconstruction replay in relative detector units.',
        'measurement_limit': 'Independent attenuation calibration, reference frames and a material ground-truth map are unavailable.',
        'next_step': 'Obtain paired calibrated optical projections with independently measured material geometry and budgets.',
    }
    return save_array_run(Path(root) / 'published_optical_pilot', 'reconstruction.npz', arrays, report)
