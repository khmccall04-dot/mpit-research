"""Replay flat estimators on matched frames and price detector-limited split reads."""

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path

import numpy as np

from reference_exposure_study import ARMS, Setting, acquisition_plan, calibrated_readings, gain_over_frames
from run_archive import file_sha256, save_array_run
from spectral_sweep import score_acquisition_arm


SCHEDULES = ('shared', 'periodic')
ESTIMATORS = ('pool', 'interpolate')
SLOTS = {'band_1': slice(0, 1), 'band_2': slice(1, 2), 'two_bands': slice(2, 4)}
METRICS = ('rmse', 'rmse_by_material', 'region_rmse_by_material')


def read_archive(run):
    run = Path(run)
    manifest = json.loads((run/'manifest.json').read_text(encoding='utf-8'))
    readings = run/'readings.npz'
    if (manifest.get('design_id') != 'mpit-reference-exposure-v1'
            or file_sha256(readings) != manifest.get('data_sha256')
            or manifest.get('raw_arm_band_order') != ['band_1', 'band_2', 'two_bands:band_1', 'two_bands:band_2']):
        raise ValueError('expected an intact MPIT reference exposure archive')
    with np.load(readings, allow_pickle=False) as data:
        raw = {name: data[name] for name in ('angles_deg', 'truth', 'analytic_path_lengths',
                                            'sample_shared', 'flat_shared', 'sample_periodic', 'flat_periodic')}
    return manifest, raw


def score_frames(sample, flat, plan, cadence, estimator, rates, angles, matrix, truth):
    calibrated = calibrated_readings(sample, flat, plan, cadence, estimator=estimator)
    result = score_acquisition_arm(calibrated, rates*plan['sample_duration'], angles, matrix, truth)
    return {name: result.get(name) for name in (*METRICS, 'status', 'invalid_rays', 'failure_kind')}


def paired_summary(records, left_name, right_name):
    """Compute right minus left with an eight-seed block SE on complete paired phantoms."""
    pairs = [record for record in records if all(record[name]['status'] == 'ok' for name in (left_name, right_name))]
    all_seeds = sorted({record['seed'] for record in records})
    expected = {seed: sum(record['seed'] == seed for record in records) for seed in all_seeds}
    complete = [seed for seed in all_seeds if sum(record['seed'] == seed for record in pairs) == expected[seed]]
    report = {'trials': len(records), 'valid_pairs': len(pairs), 'complete_seed_blocks': len(complete)}
    for name in (left_name, right_name):
        valid = [r[name] for r in records if r[name]['status'] == 'ok']
        report[name] = {'failed': len(records)-len(valid), 'invalid_rays': sum(r[name]['invalid_rays'] for r in records),
                        **{metric: np.mean([row[metric] for row in valid], axis=0).tolist()
                           if len(valid) == len(records) else None for metric in METRICS}}
    for metric in METRICS:
        deltas = [np.mean([np.asarray(r[right_name][metric]) - r[left_name][metric]
                           for r in pairs if r['seed'] == seed], axis=0) for seed in complete]
        report[f'paired_{metric}'] = {'right_minus_left': np.mean(deltas, axis=0).tolist() if deltas else None,
                                       'seed_block_se': (np.std(deltas, axis=0, ddof=1)/np.sqrt(len(deltas))).tolist()
                                       if len(deltas) > 1 else None}
    return report


def bounded_plan(setting, cadence, bands, cap, rates):
    """Find the least read overhead satisfying a conservative five-sigma linear ceiling."""
    base = acquisition_plan(setting, cadence, bands)
    max_rate = max(rates) * np.exp(setting.log_drift_bound)
    sample_max = int(np.ceil(max_rate*base['sample_duration'] / (cap-5*np.sqrt(cap+setting.read_noise_e**2))))
    flat_max = int(np.ceil(max_rate*base['flat_duration'] / (cap-5*np.sqrt(cap+setting.read_noise_e**2))))
    candidates = sorted((base['sample_frames']*s + base['flat_frames']*f, s, f)
                        for s in range(1, sample_max+1) for f in range(1, flat_max+1))
    for _, sample_reads, flat_reads in candidates:
        try:
            plan = acquisition_plan(setting, cadence, bands, sample_reads=sample_reads, flat_reads=flat_reads)
        except ValueError:
            continue
        means = [max_rate*plan['sample_duration']/sample_reads, max_rate*plan['flat_duration']/flat_reads]
        if all(m + 5*np.sqrt(m + setting.read_noise_e**2) <= cap for m in means):
            return plan
    raise ValueError('no split-read schedule fits the specified total time and linear ceiling')


def simulate_reads(start, integration, repeats, overhead, setting, factor, phases, rng):
    """Simulate separate reads and retain the sum and maximum for each reference group."""
    duration = integration/repeats
    starts = np.array(start)
    total = np.zeros_like(factor + starts[:, None, :], dtype=np.int32)
    peak = np.full_like(total, np.iinfo(np.int32).min)
    for index in range(repeats):
        gain = gain_over_frames(setting, phases, starts + index*(duration+overhead), duration, total.shape[1])
        count = rng.poisson(factor*duration*gain) + np.rint(rng.normal(0, setting.read_noise_e, total.shape)).astype(int)
        total += count.astype(np.int32)
        np.maximum(peak, count, out=peak, casting='unsafe')
    return total, peak


def run_flat_benchmark(run, root='runs'):
    manifest, raw = read_archive(run)
    angles = raw['angles_deg']
    phantoms, seeds = manifest['phantoms'], manifest['seeds']
    scenarios, capacity = [], []
    capacity_raw = {}
    for index, source in enumerate(manifest['scenarios']):
        setting = Setting(**source['setting'])
        coefficients = np.array(manifest['spectra'][setting.spectrum])
        rates = setting.open_rate * np.array([1, setting.band_2_rate_ratio])
        block = {'setting': source['setting'], 'plans': {key: source['plans'][key] for key in SCHEDULES}, 'arms': {}}
        for cadence in SCHEDULES:
            block['arms'][cadence] = {}
            for arm, bands in ARMS.items():
                selection = list(bands)
                plan = source['plans'][cadence][arm]
                records = []
                for pi, phantom in enumerate(phantoms):
                    for si, seed in enumerate(seeds):
                        key = (index, pi, si, SLOTS[arm])
                        sample, flat = (raw[f'{kind}_{cadence}'][key] for kind in ('sample', 'flat'))
                        outputs = {estimator: score_frames(sample, flat, plan, cadence, estimator, rates[selection],
                                                          angles, coefficients[selection], raw['truth'][pi])
                                   for estimator in ESTIMATORS}
                        old = source['trials'][pi*len(seeds)+si]['results'][cadence][arm]
                        control = outputs['pool' if cadence == 'shared' else 'interpolate']
                        if old['status'] != control['status'] or old['invalid_rays'] != control['invalid_rays']:
                            raise ValueError('the original flat control failed to replay')
                        if control['status'] == 'ok':
                            np.testing.assert_allclose(control['rmse_by_material'], old['rmse_by_material'], atol=1e-12, rtol=0)
                            np.testing.assert_allclose(control['rmse'], old['rmse'], atol=1e-12, rtol=0)
                        records.append(dict(outputs, phantom=phantom, seed=seed))
                block['arms'][cadence][arm] = dict(paired_summary(records, *ESTIMATORS), records=records)
        scenarios.append(block)
        if setting.case != 'nominal' or setting.open_rate != 20000 or setting.log_drift_bound not in (0, .08, .16):
            continue
        for cap in (2324, 10000, 20000):
            for cadence in SCHEDULES:
                for arm, bands in ARMS.items():
                    selection = list(bands)
                    plan = bounded_plan(setting, cadence, bands, cap, rates[selection])
                    prefix = f'case_{index}_{cap}_{cadence}_{arm}'
                    samples, flats, sn, fn, records = [], [], [], [], []
                    for pi, phantom in enumerate(phantoms):
                        transmission = np.exp(-np.einsum('bm,mda->bda', coefficients[selection], raw['analytic_path_lengths'][pi]))
                        factor = rates[selection, None, None]
                        for seed in seeds:
                            phases = np.random.default_rng([seed, pi]).uniform(0, 2*np.pi, (2, 2))[selection]
                            rng = np.random.default_rng([seed, pi, cap, SCHEDULES.index(cadence), list(ARMS).index(arm), index])
                            sample, sample_peak = simulate_reads(plan['sample_start'], plan['sample_duration'], plan['sample_reads'],
                                                                 plan['read_overhead'], setting, factor*transmission, phases, rng)
                            flat, flat_peak = simulate_reads(plan['flat_start'], plan['flat_duration'], plan['flat_reads'],
                                                             plan['read_overhead'], setting,
                                                             np.broadcast_to(factor, (*transmission.shape[:2], 1)), phases, rng)
                            samples.append(sample)
                            flats.append(flat)
                            sn.append(sample_peak)
                            fn.append(flat_peak)
                            observed_sample = np.where(sample_peak <= cap, sample, np.nan)
                            observed_flat = np.where(flat_peak <= cap, flat, np.nan)
                            outputs = {estimator: score_frames(observed_sample, observed_flat, plan, cadence, estimator,
                                                              rates[selection], angles, coefficients[selection], raw['truth'][pi])
                                       for estimator in ESTIMATORS}
                            records.append(dict(outputs, phantom=phantom, seed=seed))
                    capacity_raw.update({f'{prefix}_{name}': np.stack(values) for name, values in
                                         (('sample', samples), ('flat', flats), ('sample_peak', sn), ('flat_peak', fn))})
                    capacity.append(dict(paired_summary(records, *ESTIMATORS), setting=source['setting'], cadence=cadence,
                                         arm=arm, ceiling_e=cap, plan=plan, raw_prefix=prefix, records=records))
    report = {'schema_version': 1, 'timestamp_utc': datetime.now(timezone.utc).isoformat(),
              'source_data_sha256': manifest['data_sha256'], 'source_manifest_sha256': file_sha256(Path(run)/'manifest.json'),
              'code_sha256': {name: file_sha256(Path(__file__).with_name(name)) for name in (
                  'flat_field_benchmark.py', 'reference_exposure_study.py', 'spectral_sweep.py', 'material_reconstruction.py')},
              'archived_replay': scenarios, 'detector_capacity_sensitivity': capacity,
              'capacity_assumptions': 'Illustrative linear ceiling per simulated detector bin and read. Subreads share one '
                                      'blank cycle per reference group. Each subread adds read noise and readout time. An '
                                      'above-ceiling read masks the group. Synthetic gains follow the v0.1.7 model.'}
    return save_array_run(Path(root)/'flat_field_benchmark', 'split_readings.npz', capacity_raw, report)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run', type=Path)
    paths, result = run_flat_benchmark(parser.parse_args().run)
    print(paths)
    print(f"Replayed {len(result['archived_replay'])} archived cases and {len(result['detector_capacity_sensitivity'])} capacity arms")
