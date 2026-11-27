"""Repeat the exploratory glass-transmission comparison against NBS Table 6."""

from datetime import datetime, timezone
from hashlib import sha256
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory


DATASET_PATH = Path(__file__).with_name('benchmarks') / 'nbs_neutral_glass_440nm.json'


def run_glass_benchmark(root='runs'):
    """Fit the two normal-incidence endpoints and report the held-out midpoint."""
    raw_dataset = DATASET_PATH.read_bytes()
    dataset = json.loads(raw_dataset)
    normal = next(row for row in dataset['measurements'] if row['incidence_deg'] == 0)
    thin_mm, midpoint_mm, thick_mm = dataset['nominal_thickness_mm']
    thin_pct, measured_pct, thick_pct = normal['transmittance_percent']

    # T is a fraction in the model. The shared surface factor cancels in the endpoint ratio.
    attenuation = math.log(thin_pct / thick_pct) / (thick_mm - thin_mm)
    surface_factor = (thin_pct / 100) * math.exp(attenuation * thin_mm)
    predicted_pct = thin_pct * math.exp(-attenuation * (midpoint_mm - thin_mm))
    residual_pp = measured_pct - predicted_pct

    now = datetime.now(timezone.utc)
    report = {
        'benchmark': 'glass_slab_440nm',
        'timestamp_utc': now.isoformat(),
        'dataset_sha256': sha256(raw_dataset).hexdigest(),
        'benchmark_code_sha256': sha256(Path(__file__).read_bytes()).hexdigest(),
        'dataset': dataset,
        'model': {
            'equation': 'T(d) = S * exp(-mu * d)',
            'attenuation_per_mm': attenuation,
            'surface_transmission_factor': surface_factor,
            'assumptions': [
                'Use the nominal thicknesses as path lengths at normal incidence.',
                'Use one bulk attenuation coefficient and one surface transmission factor across specimens.',
            ],
        },
        'fit': {
            'incidence_deg': normal['incidence_deg'],
            'points': [
                {'nominal_thickness_mm': thin_mm, 'measured_transmittance_percent': thin_pct},
                {'nominal_thickness_mm': thick_mm, 'measured_transmittance_percent': thick_pct},
            ],
        },
        'held_out': {
            'nominal_thickness_mm': midpoint_mm,
            'measured_transmittance_percent': measured_pct,
            'predicted_transmittance_percent': predicted_pct,
            'measured_minus_predicted_percentage_points': residual_pp,
            'measured_minus_predicted_percent_of_measurement': 100 * residual_pp / measured_pct,
        },
        'assessment': {
            'status': 'exploratory',
            'passed': None,
            'reason': 'Specimen-level uncertainties and a prespecified acceptance criterion are needed.',
            'required_uncertainty_inputs': [
                'Actual specimen thicknesses and thickness uncertainties.',
                'Transmittance uncertainties and any shared measurement errors.',
            ],
        },
    }

    runs = Path(root)
    runs.mkdir(parents=True, exist_ok=True)
    stamp = now.strftime('%Y%m%dT%H%M%S_%fZ')
    with TemporaryDirectory(prefix='.glass-', dir=runs) as pending:
        staging = Path(pending)
        token = staging.name.removeprefix('.glass-')
        destination = runs / f'{stamp}_glass_440nm_{token}.json'
        output = staging / 'report.json'
        output.write_text(json.dumps(report, indent=2, allow_nan=False) + '\n', encoding='utf-8')
        output.replace(destination)

    return destination, report
