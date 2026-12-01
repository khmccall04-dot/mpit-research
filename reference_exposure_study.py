"""Compare flat-field cadences and spectral arms at equal simulated scan time."""

from dataclasses import asdict, dataclass, replace
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import skimage

from projection_calibration import calibrate_projections
from regularization_design import SPECTRA
from run_archive import file_sha256, save_array_run
from spectral_sweep import score_acquisition_arm


DESIGN_ID = 'mpit-reference-exposure-v1'
VIEWS = 60
TOTAL_TIME = 60.0
SEEDS = tuple(range(9101, 9109))
CADENCES = ('shared', 'periodic', 'per_angle')
ARMS = {'band_1': (0,), 'band_2': (1,), 'two_bands': (0, 1)}


@dataclass(frozen=True)
class Setting:
    case: str
    open_rate: int
    log_drift_bound: float
    spectrum: str = 'well_separated'
    drift_shape: str = 'patterned'
    band_2_rate_ratio: float = 1.0
    read_noise_e: float = 3.0
    flat_fraction: float = 0.20
    frame_overhead: float = 0.02
    band_switch: float = 0.05
    blank_cycle: float = 0.05
    angle_move: float = 0.05


def design_settings():
    for rate in (500, 2000, 20000):
        for drift in (0.0, 0.03, 0.08, 0.16):
            yield Setting('nominal', rate, drift)
    for rate in (500, 20000):
        for drift in (0.0, 0.08):
            base = Setting('nominal', rate, drift)
            yield replace(base, case='near_parallel', spectrum='near_parallel')
            yield replace(base, case='high_overhead_and_read_noise', read_noise_e=6.0,
                          frame_overhead=0.08, band_switch=0.15, blank_cycle=0.12)
        base = Setting('nominal', rate, 0.08)
        yield replace(base, case='half_band_2_rate', band_2_rate_ratio=0.5)
        yield replace(base, case='shorter_flat_integration', flat_fraction=0.10)
        yield replace(base, case='longer_flat_integration', flat_fraction=0.35)
        yield replace(base, case='spatially_uniform_drift', log_drift_bound=0.16, drift_shape='uniform')
    dim = Setting('nominal', 500, 0.08)
    yield replace(dim, case='high_overhead_only', frame_overhead=0.08, band_switch=0.15, blank_cycle=0.12)
    yield replace(dim, case='higher_read_noise_only', read_noise_e=6.0)


def acquisition_plan(setting, cadence, bands, *, sample_reads=1, flat_reads=1):
    """Schedule the sequential sample and reference frames and balance their time ledger."""
    anchors = {'shared': (0, VIEWS - 1), 'periodic': (0, 15, 30, 45, VIEWS - 1),
               'per_angle': tuple(range(VIEWS))}[cadence]
    sample_count = VIEWS * len(bands)
    flat_count = len(anchors) * len(bands)
    switches = VIEWS if len(bands) == 2 else 0
    ledger = {
        'frame_overhead': (sample_count*sample_reads + flat_count*flat_reads) * setting.frame_overhead,
        'band_switch': switches * setting.band_switch,
        'blank_cycle': flat_count * setting.blank_cycle,
        'angle_move': VIEWS * setting.angle_move,
    }
    overhead = sum(ledger.values())
    free = TOTAL_TIME - overhead
    if free <= 0 or not 0 < setting.flat_fraction < 1:
        raise ValueError('the time budget must leave positive sample and flat integration')
    ledger.update(sample_integration=free * (1-setting.flat_fraction), flat_integration=free * setting.flat_fraction)
    sample_duration = ledger['sample_integration'] / sample_count
    flat_duration = ledger['flat_integration'] / flat_count
    lookup = {angle: index for index, angle in enumerate(anchors)}
    sample_start = np.empty((len(bands), VIEWS))
    flat_start = np.empty((len(bands), len(anchors)))
    now = 0.0
    previous = None
    for view in range(VIEWS):
        now += setting.angle_move
        order = range(len(bands)) if view % 2 == 0 else reversed(range(len(bands)))
        for row in order:
            if previous is not None and row != previous:
                now += setting.band_switch
            previous = row
            frames = ('flat', 'sample') if view < VIEWS - 1 else ('sample', 'flat')
            for frame in frames:
                if frame == 'sample':
                    sample_start[row, view] = now
                    now += sample_duration + sample_reads*setting.frame_overhead
                elif view in lookup:
                    now += setting.blank_cycle / 2
                    flat_start[row, lookup[view]] = now
                    now += flat_duration + flat_reads*setting.frame_overhead + setting.blank_cycle / 2
    if not np.isclose(now, TOTAL_TIME, rtol=0, atol=1e-10):
        raise RuntimeError('acquisition timeline does not match its time ledger')
    return dict(ledger, elapsed=TOTAL_TIME, sample_frames=sample_count, flat_frames=flat_count,
                band_switches=switches, blank_cycles=flat_count, sample_start=sample_start.tolist(),
                flat_start=flat_start.tolist(), anchors=list(anchors), sample_duration=sample_duration,
                flat_duration=flat_duration, sample_reads=sample_reads, flat_reads=flat_reads,
                read_overhead=setting.frame_overhead,
                time_for_full_sample_integration=overhead + TOTAL_TIME/(1-setting.flat_fraction))


def flat_weights(plan, estimator):
    """Return the per-band linear reference weights, indexed by sample view and flat group."""
    count = len(plan['anchors'])
    sample_times = np.asarray(plan['sample_start'])
    if estimator == 'pool':
        return np.full((*sample_times.shape, count), 1 / count)
    if estimator == 'adjacent':
        if count != sample_times.shape[1]:
            raise ValueError('adjacent references require one flat for every sample view')
        return np.broadcast_to(np.eye(count), (len(sample_times), count, count))
    if estimator != 'interpolate':
        raise ValueError(f'unknown flat estimator {estimator!r}')
    read_overhead = plan.get('read_overhead', 0)
    sample_times = sample_times + (plan['sample_duration'] + (plan.get('sample_reads', 1)-1)*read_overhead)/2
    flat_times = np.asarray(plan['flat_start']) + (plan['flat_duration'] + (plan.get('flat_reads', 1)-1)*read_overhead)/2
    return np.array([[np.interp(sample, flat, basis) for basis in np.eye(count)]
                     for sample, flat in zip(sample_times, flat_times, strict=True)]).transpose(0, 2, 1)


def calibrated_readings(sample, flat, plan, cadence, *, estimator=None):
    """Convert flats to their sample-exposure equivalents and reuse the production calibration."""
    sample_duration, flat_duration = plan['sample_duration'], plan['flat_duration']
    equivalent = flat * (sample_duration / flat_duration)
    if estimator is None:
        estimator = {'shared': 'pool', 'periodic': 'interpolate', 'per_angle': 'adjacent'}[cadence]
    if estimator == 'pool':
        equivalent = equivalent.mean(axis=-1, keepdims=True)
    elif estimator != 'adjacent':
        weights = flat_weights(plan, estimator)
        # A NaN flags a saturated contributing read. Zero-weight anchors do not invalidate a ray.
        bad = np.einsum('bdf,bvf->bdv', ~np.isfinite(equivalent), weights) > 0
        equivalent = np.einsum('bdf,bvf->bdv', np.where(np.isfinite(equivalent), equivalent, 0), weights)
        equivalent[bad] = np.nan
    dark = np.zeros((sample.shape[0], 1, sample.shape[1], 1))
    return calibrate_projections(sample[:, None], dark, equivalent[:, None], None)


def gain_over_frames(setting, phases, starts, duration, detectors):
    # Average instantaneous positive gain over five equal exposure subintervals.
    time = (np.asarray(starts)[:, None, :, None] + (np.arange(5) + 0.5)*duration/5) / TOTAL_TIME
    phase = phases[:, :, None, None]
    if setting.drift_shape == 'patterned':
        bins = np.arange(detectors)[None, :, None, None]
        slow_shape = 0.50 + 0.50*np.cos(2*np.pi*bins/12)
        fast_shape = np.sin(2*np.pi*bins/21)
    else:
        slow_shape = fast_shape = 1.0
    shape = (0.6*slow_shape*np.sin(2*np.pi*time + phase[:, :1])
             + 0.4*fast_shape*np.sin(6*np.pi*time + phase[:, 1:]))
    return np.exp(setting.log_drift_bound * shape).mean(axis=-1)


def draw_readings(setting, plan, transmission, phases, rng, band_rates):
    """Record Poisson electrons plus rounded, independent Gaussian read noise."""
    rates = band_rates[:, None, None]
    detectors = transmission.shape[1]
    sample_mean = (rates * plan['sample_duration'] * transmission
                   * gain_over_frames(setting, phases, plan['sample_start'], plan['sample_duration'], detectors))
    flat_mean = (rates * plan['flat_duration']
                 * gain_over_frames(setting, phases, plan['flat_start'], plan['flat_duration'], detectors))
    flat_mean = np.broadcast_to(flat_mean, (len(rates), detectors, len(plan['anchors'])))
    return tuple((rng.poisson(mean) + np.rint(rng.normal(0, setting.read_noise_e, mean.shape))).astype(np.int32)
                 for mean in (sample_mean, flat_mean))


def summarize(trials):
    summaries = {}
    for cadence in CADENCES:
        entries = {}
        for name in ARMS:
            rows = [trial['results'][cadence][name] for trial in trials]
            ok = [row for row in rows if row['status'] == 'ok']
            full = len(ok) == len(rows)
            entries[name] = {
                'mean_rmse': float(np.mean([row['rmse'] for row in ok])) if full else None,
                'mean_rmse_by_material': np.mean([row['rmse_by_material'] for row in ok], axis=0).tolist() if full else None,
                'successful': len(ok), 'trials': len(rows),
                'invalid_rays': sum(row['invalid_rays'] for row in rows),
            }
        summaries[cadence] = entries
    rankings = {}
    for label, allowed in (('one_band', ('band_1', 'band_2')), ('two_bands', ('two_bands',))):
        choices = [(score['mean_rmse'], cadence, name) for cadence, entries in summaries.items()
                   for name, score in entries.items() if name in allowed and score['mean_rmse'] is not None]
        if choices:
            mean_error, cadence, name = min(choices)
            rankings[label] = dict(mean_rmse=mean_error, cadence=cadence, arm=name)
    return {'by_cadence': summaries, 'lowest_observed_means': rankings}


def run_reference_exposure_study(phantoms, root='runs'):
    angles = np.linspace(0, 180, VIEWS, endpoint=False)
    settings = list(design_settings())
    phantom_names = list(phantoms)
    paths = np.stack([phantoms[name][0] for name in phantom_names])
    truth = np.stack([phantoms[name][1] for name in phantom_names])
    detectors = paths.shape[-2]
    common_shape = (len(settings), len(phantoms), len(SEEDS), len(ARMS) + 1, detectors)
    raw = {f'{kind}_{cadence}': np.empty((*common_shape, size), dtype=np.int32)
           for cadence, flats in zip(CADENCES, (2, 5, VIEWS), strict=True)
           for kind, size in (('sample', VIEWS), ('flat', flats))}
    scenarios = []
    for scenario_index, setting in enumerate(settings):
        matrix = np.array(SPECTRA[setting.spectrum])
        rates = setting.open_rate * np.array([1, setting.band_2_rate_ratio])
        plans = {cadence: {name: acquisition_plan(setting, cadence, bands) for name, bands in ARMS.items()}
                 for cadence in CADENCES}
        trials = []
        for phantom_index, phantom_name in enumerate(phantom_names):
            transmission = np.exp(-np.einsum('bm,mda->bda', matrix, paths[phantom_index]))
            for seed_index, seed in enumerate(SEEDS):
                phases = np.random.default_rng([seed, phantom_index]).uniform(0, 2*np.pi, (2, 2))
                results = {cadence: {} for cadence in CADENCES}
                for cadence_index, cadence in enumerate(CADENCES):
                    start = 0
                    for arm_index, (name, bands) in enumerate(ARMS.items()):
                        indices = list(bands)
                        slots = slice(start, start + len(bands))
                        start += len(bands)
                        plan = plans[cadence][name]
                        rng = np.random.default_rng([seed, phantom_index, cadence_index, arm_index + 1, scenario_index])
                        sample, flat = draw_readings(setting, plan, transmission[indices], phases[indices], rng, rates[indices])
                        key = (scenario_index, phantom_index, seed_index, slots)
                        raw[f'sample_{cadence}'][key] = sample
                        raw[f'flat_{cadence}'][key] = flat
                        calibrated = calibrated_readings(sample, flat, plan, cadence)
                        result = score_acquisition_arm(calibrated, rates[indices]*plan['sample_duration'], angles,
                                                       matrix[indices], truth[phantom_index])
                        result['nominal_open_sample_electrons_per_ray'] = result.pop('photons_per_ray')
                        results[cadence][name] = result
                trials.append({'phantom': phantom_name, 'seed': seed, 'results': results})
        scenarios.append({'setting': asdict(setting), 'plans': plans, 'summary': summarize(trials), 'trials': trials})
    report = {
        'schema_version': 1, 'design_id': DESIGN_ID, 'timestamp_utc': datetime.now(timezone.utc).isoformat(),
        'scientific_status': 'synthetic detector and scan-time sensitivity, with illustrative parameters',
        'detector_model': 'Poisson detected electrons plus quantized Gaussian read noise. Dark offset known and stable. '
                          'No saturation, motion, afterglow or incoherent gain jumps.',
        'gain_model': 'Two band-specific random-phase harmonics with one and three cycles per scan. '
                      'log_drift_bound bounds absolute log gain. Patterned drift varies across detector bins. '
                      'Simulated exposures average gain over five time samples.',
        'time_model': 'Sequential bands and interleaved flats. One blank cycle per flat frame. Fixed angle, read '
                      'and switch costs. Dark measurements are assumed pre-calibrated and amortized outside scans.',
        'reference_models': {'shared': 'Pool the before-first and after-last reference rates',
                             'periodic': 'Interpolate the five measured rates in time per band and detector bin',
                             'per_angle': 'Use the immediately adjacent reference at each angle and band'},
        'metric': 'Mean clipped two-material map RMSE across both phantoms and seeds. Report null when any trial fails. '
                  'All arms score both materials. A single band uses the existing minimum-norm comparator.',
        'pairing': 'An independent shot and read draw per arm. Drift phase is paired across conditions and arms '
                   'for the same seed and phantom.',
        'total_time': TOTAL_TIME, 'views': VIEWS, 'seeds': SEEDS, 'phantoms': phantom_names,
        'spectra': SPECTRA, 'software': {'numpy': np.__version__, 'scikit_image': skimage.__version__},
        'raw_axes': ['scenario', 'phantom', 'seed', 'arm_band', 'detector', 'sample_or_flat_frame'],
        'raw_arm_band_order': ['band_1', 'band_2', 'two_bands:band_1', 'two_bands:band_2'],
        'code_sha256': {name: file_sha256(Path(__file__).with_name(name)) for name in (
            'mpit.py', 'reference_exposure_study.py', 'regularization_design.py', 'spectral_sweep.py',
            'projection_calibration.py', 'material_reconstruction.py', 'run_archive.py')},
        'scenarios': scenarios,
    }
    return save_array_run(Path(root) / 'reference_exposure_study', 'readings.npz',
                          dict(raw, angles_deg=angles, truth=truth, analytic_path_lengths=paths), report)
