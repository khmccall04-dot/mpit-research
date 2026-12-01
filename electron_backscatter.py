"""Compare a published 20 keV empirical baseline with bulk electron measurements."""

from datetime import datetime, timezone
from hashlib import sha256
from pathlib import Path
import re

import numpy as np

from run_archive import file_sha256, save_array_run


ARCHIVE_DOI = '10.5281/zenodo.7810951'
ARTICLE_DOI = '10.1002/mp.16604'
ENERGY_KEV = 20.0
ATOMIC_NUMBERS = {'C': 6, 'Al': 13, 'Si': 14, 'Ti': 22, 'Fe': 26,
                  'Ni': 28, 'Cu': 29, 'W': 74, 'Au': 79}
GOLD_REFERENCE = 'https://pml.nist.gov/PhysRefData/Handbook/Tables/goldtable1_a.htm'
GOLD_ARCHIVE_MEMBER = 'Energy dependence (txt)/Au.txt'
GOLD_ARCHIVE_MEMBER_SHA256 = 'f5aef58fb080a95ca3419cd076025ef4a8d00bbf96a07b9d37e4fd7298b3bc7b'
BASELINE_REFERENCE = 'https://ntrs.nasa.gov/api/citations/19970037699/downloads/19970037699.pdf'


def read_energy_table(path):
    """Keep each 20 keV measurement and the archive's source-block identifier."""
    raw = path.read_bytes()
    header, _, columns, *lines = raw.decode('utf-8-sig').splitlines()
    header_match = re.search(r'\(Z\s*=\s*(\d+)\)', header)
    if not header_match or columns.split('\t')[:3] != ['E(keV)', 'η(%)', 'Reference']:
        raise ValueError(f'{path.name}: expected an elemental Akbari energy table')
    reference, qualifier = None, ''
    observations = []
    for line_number, line in enumerate(lines, start=4):
        if not line.strip():
            continue
        energy, coefficient, *notes = (value.strip() for value in line.split('\t'))
        reference_field = notes[0] if notes else ''
        if reference_field:
            match = re.fullmatch(r'\((\d+)\)\s*(.*)', reference_field)
            if not match:
                raise ValueError(f'{path.name}:{line_number}: unexpected source reference')
            reference, qualifier = int(match[1]), match[2]
        if float(energy) != ENERGY_KEV:
            continue
        measured = float(coefficient)
        if reference is None or not 0 <= measured <= 100:
            raise ValueError(f'{path.name}:{line_number}: missing reference or invalid coefficient')
        observations.append({
            'source_line': line_number,
            'source_reference': reference,
            'source_block_qualifier': qualifier,
            'source_row_comments': [note for note in notes[1:] if note],
            'measured_percent': measured,
        })
    if not observations:
        raise ValueError(f'{path.name}: no measurements at exactly {ENERGY_KEV:g} keV')
    return int(header_match[1]), sha256(raw).hexdigest(), observations


def run_electron_backscatter(source_directory, root='runs'):
    """Compare Reuter's fixed polynomial against the archived measurement series."""
    source_directory = Path(source_directory).resolve()
    elements = {}
    report_rows = []
    for symbol, atomic_number in ATOMIC_NUMBERS.items():
        path = source_directory / f'{symbol}.txt'
        header_z, digest, rows = read_energy_table(path)
        if header_z != atomic_number and not (symbol == 'Au' and header_z == 74
                                               and digest == GOLD_ARCHIVE_MEMBER_SHA256):
            raise ValueError(f'{path.name}: unexpected atomic number {header_z}')

        # The polynomial returns a fraction of the incident primary-electron count.
        z = atomic_number
        predicted = 100 * (-0.0254 + 0.016 * z - 1.86e-4 * z**2 + 8.3e-7 * z**3)
        measured = np.array([row['measured_percent'] for row in rows])
        errors = predicted - measured
        elements[symbol] = {
            'atomic_number_used': atomic_number,
            'archive_header_atomic_number': header_z,
            'source_file': path.name,
            'source_file_sha256': digest,
            'observations': len(rows),
            'reference_count': len({row['source_reference'] for row in rows}),
            'measured_min_percent': float(measured.min()),
            'measured_median_percent': float(np.median(measured)),
            'measured_max_percent': float(measured.max()),
            'predicted_percent': predicted,
            'mean_absolute_error_pp': float(np.abs(errors).mean()),
        }
        report_rows.extend({'element': symbol, 'predicted_percent': predicted,
                            'predicted_minus_measured_pp': float(error), **row}
                           for row, error in zip(rows, errors, strict=True))

    errors = np.array([row['predicted_minus_measured_pp'] for row in report_rows])
    report = {
        'schema_version': 1,
        'timestamp_utc': datetime.now(timezone.utc).isoformat(),
        'benchmark': 'bulk_element_electron_backscatter_20keV',
        'dataset_doi': ARCHIVE_DOI,
        'dataset_article_doi': ARTICLE_DOI,
        'source_collection': 'Energy dependence (txt)',
        'source_license': 'CC BY 4.0',
        'analysis_code_sha256': file_sha256(__file__),
        'incident_energy_keV': ENERGY_KEV,
        'incidence_degrees_from_surface_normal': 0,
        'baseline': 'Reuter empirical polynomial fit to Heinrich 20 keV data',
        'baseline_reference': BASELINE_REFERENCE,
        'assessment': 'Descriptive comparison with published bulk measurements. '
                      'Source overlap with the original fit and measurement uncertainties '
                      'are unresolved. No statistical validation decision is assigned.',
        'source_metadata_corrections': [{
            'file': 'Au.txt', 'archive_atomic_number': elements['Au']['archive_header_atomic_number'],
            'atomic_number_used': 79, 'reference': GOLD_REFERENCE, 'archive_member': GOLD_ARCHIVE_MEMBER,
            'archive_member_sha256': GOLD_ARCHIVE_MEMBER_SHA256, 'archive_doi': ARCHIVE_DOI,
        }] if elements['Au']['archive_header_atomic_number'] != 79 else [],
        'observations': len(report_rows),
        'mean_error_pp': float(errors.mean()),
        'mean_absolute_error_pp': float(np.abs(errors).mean()),
        'equal_element_mean_absolute_error_pp': float(np.mean([
            element['mean_absolute_error_pp'] for element in elements.values()
        ])),
        'rmse_pp': float(np.sqrt(np.mean(errors**2))),
        'elements': elements,
        'rows': report_rows,
    }
    arrays = {
        'element': np.array([row['element'] for row in report_rows]),
        'source_line': np.array([row['source_line'] for row in report_rows]),
        'source_reference': np.array([row['source_reference'] for row in report_rows]),
        'measured_percent': np.array([row['measured_percent'] for row in report_rows]),
        'predicted_percent': np.array([row['predicted_percent'] for row in report_rows]),
    }
    return save_array_run(Path(root) / 'electron_backscatter', 'observations.npz', arrays, report)
