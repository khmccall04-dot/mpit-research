"""Calibrate, evaluate, and audit the issue #1 equal-time direct-transmission study."""

import argparse
import csv
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
import json
from pathlib import Path

import numpy as np

from projection_calibration import calibrate_projections
from run_archive import file_sha256, save_array_run


DESIGN = 'mpit-three-specimen-v1'
ELAPSED = 60.0
FIT_N, CUTOFF_N, HOLDOUT_N = 384, 512, 1024
SEED = {'fit': 72031, 'cutoff': 83249, 'holdout': 94561}
ARMS = {'band_1': (0,), 'band_2': (1,), 'split_50_50': (0, 1)}
SPECIMENS = {'A': (.0135, .0060), 'B_matches_band_1': (.0135, .0450),
             'B_matches_band_2': (.0018, .0060), 'blank': (0., 0.)}
CONTROLS = tuple(name for name in SPECIMENS if name != 'A')
CODE = Path(__file__)


@dataclass(frozen=True)
class Setting:
    name: str
    rate: int
    drift: float = 0.0
    band_2_rate_ratio: float = 1.0
    amount_cv: float = 0.0
    switch: float = .05
    read_noise: float = 3.0
    ceiling: int = 10000
    frame_time: float = .02
    insertion_time: float = .05
    flat_fraction: float = .20


def settings():
    return [*(Setting(f'stable_{rate}', rate) for rate in (500, 2000, 8000, 20000, 40000)),
            Setting('drift_20000', 20000, drift=.008), Setting('drift_40000', 40000, drift=.008),
            Setting('dim_band_2_40000', 40000, band_2_rate_ratio=.25),
            Setting('preparation_40000', 40000, amount_cv=.05),
            Setting('slow_switch_40000', 40000, switch=12)]


def band_rates(setting, bands):
    return np.array([setting.rate, setting.rate*setting.band_2_rate_ratio])[list(bands)]


def time_plan(setting, bands):
    """Build two equally timed acquisition orders with ceiling-limited subreads."""
    band_count = len(bands)
    fixed = band_count*2*setting.insertion_time + (band_count-1)*setting.switch
    max_rate = max(band_rates(setting, bands))*np.exp(setting.drift)
    limit = setting.ceiling - 6*np.sqrt(setting.ceiling+setting.read_noise**2)
    upper_sample = int(np.ceil(max_rate*ELAPSED*(1-setting.flat_fraction)/(band_count*limit)))
    upper_flat = int(np.ceil(max_rate*ELAPSED*setting.flat_fraction/(2*band_count*limit)))
    candidates = sorted((s+2*f, s, f) for s in range(1, upper_sample+1) for f in range(1, upper_flat+1))
    for calls, sample_reads, flat_reads in candidates:
        read_time = calls*band_count*setting.frame_time
        available = ELAPSED-fixed-read_time
        if available <= 0:
            continue
        sample_time = available*(1-setting.flat_fraction)/band_count
        flat_time = available*setting.flat_fraction/(2*band_count)
        if max_rate*max(sample_time/sample_reads, flat_time/flat_reads) <= limit:
            break
    else:
        raise ValueError('no exposure plan meets the ceiling and elapsed time')
    duration = (flat_time, sample_time, flat_time)
    reads = (flat_reads, sample_reads, flat_reads)
    starts = np.empty((2, band_count, 3))
    for order in range(2):
        clock = 0.0
        for sequence, row in enumerate((range(band_count) if order == 0 else reversed(range(band_count)))):
            if sequence:
                clock += setting.switch
            for group in range(3):
                if group:
                    clock += setting.insertion_time
                starts[order, row, group] = clock
                clock += duration[group] + reads[group]*setting.frame_time
        if not np.isclose(clock, ELAPSED, atol=1e-10, rtol=0):
            raise RuntimeError('elapsed-time ledger failed')
    return {'starts': starts.tolist(), 'integration_per_band': duration, 'reads_per_band': reads,
            'sample_integration': band_count*sample_time, 'flat_integration': 2*band_count*flat_time,
            'readout': read_time, 'insert_remove': 2*band_count*setting.insertion_time,
            'switch': (band_count-1)*setting.switch, 'elapsed': ELAPSED}


def observe(setting, bands, plan, case_index, specimen_index, stage, n):
    """Generate trial-level sums and maximum subreads without sharing shot noise between arms."""
    sessions = np.random.default_rng([SEED[stage], case_index, specimen_index])
    phases = sessions.uniform(0, 2*np.pi, (n, 2, 2))[:, list(bands)]
    amount = np.exp(sessions.normal(-setting.amount_cv**2/2, setting.amount_cv, n))
    order = sessions.integers(0, 2, n)
    starts = np.asarray(plan['starts'])[order]
    constants = np.array(tuple(SPECIMENS.values())[specimen_index])[list(bands)]
    transmission = np.exp(-amount[:, None]*constants)
    rng = np.random.default_rng([SEED[stage], case_index, specimen_index, 1+list(ARMS.values()).index(bands)])
    total = np.zeros((n, len(bands), 3), dtype=np.int32)
    peak = np.full_like(total, np.iinfo(np.int32).min)
    rates = band_rates(setting, bands)[None]
    for group, (length, reps) in enumerate(zip(plan['integration_per_band'], plan['reads_per_band'], strict=True)):
        dwell = length/reps
        intensity = rates * transmission if group == 1 else rates
        for read in range(reps):
            if setting.drift:
                time = (starts[:, :, group, None] + read*(dwell+setting.frame_time)
                        + (np.arange(3)+.5)*dwell/3) / ELAPSED
                motion = .65*np.sin(2*np.pi*time+phases[:, :, :1]) + .35*np.sin(6*np.pi*time+phases[:, :, 1:])
                gain = np.exp(setting.drift*motion).mean(axis=-1)
            else:
                gain = 1
            counts = rng.poisson(intensity*dwell*gain + np.zeros((n, len(bands))))
            counts = counts + np.rint(rng.normal(0, setting.read_noise, counts.shape)).astype(int)
            total[:, :, group] += counts.astype(np.int32)
            np.maximum(peak[:, :, group], counts, out=peak[:, :, group], casting='unsafe')
    return np.stack((total, peak), axis=-1)


def attenuations(raw, plan, ceiling):
    """Scale the pooled flats to sample exposure before running the native calibrator."""
    totals, peaks = raw[..., 0], raw[..., 1]
    duration = plan['integration_per_band']
    sample = totals[:, :, 1].T[:, None, :, None]
    pooled = .5*(totals[:, :, 0].astype(float)+totals[:, :, 2]) * (duration[1]/duration[0])
    pooled = pooled.T[:, None, :, None]
    cal = calibrate_projections(sample, np.zeros_like(pooled), pooled, None)
    valid = cal['valid'][:, :, 0].all(axis=0) & (peaks <= ceiling).all(axis=(1, 2))
    return cal['attenuation'][:, :, 0].T, valid


def fit_rule(data):
    """Minimum standardized discrimination margin against each of the three controls."""
    means = data.mean(axis=1)
    centered = (data-means[:, None]).reshape(-1, data.shape[-1])
    cov = centered.T@centered / (len(centered)-len(SPECIMENS))
    diff = means[0]-means[1:]
    weights = np.linalg.solve(cov + 1e-10*np.eye(len(cov)), diff.T).T
    norm = np.sqrt(np.sum((weights@cov)*weights, axis=1))
    directions = weights/np.maximum(norm[:, None], 1e-12)
    offsets = np.sum(.5*(means[0]+means[1:])*directions, axis=1)
    return {'class_means': means.tolist(), 'directions': directions.tolist(), 'offsets': offsets.tolist()}


def scores(attenuation, rule):
    return np.min(attenuation@np.asarray(rule['directions']).T - rule['offsets'], axis=-1)


def calibration(root):
    arrays, cases = {}, []
    rank = int(np.ceil(.99*(CUTOFF_N+1)))
    for i, setting in enumerate(settings()):
        arms = {}
        for name, bands in ARMS.items():
            plan = time_plan(setting, bands)
            expected = {}
            n_failed = {}
            for stage, size in (('fit', FIT_N), ('cutoff', CUTOFF_N)):
                raw = np.stack([observe(setting, bands, plan, i, j, stage, size) for j in range(len(SPECIMENS))])
                values, valid = zip(*(attenuations(observed, plan, setting.ceiling) for observed in raw), strict=True)
                arrays[f'{i}_{name}_{stage}'] = raw
                expected[stage] = np.stack(values)
                n_failed[stage] = [int(np.count_nonzero(~v)) for v in valid]
            arm = {'plan': plan, 'calibration_failures': n_failed, 'rule': None}
            if not any(sum(x) for x in n_failed.values()):
                rule = fit_rule(expected['fit'])
                control_scores = np.sort(scores(expected['cutoff'][1:], rule), axis=1)
                cutoffs = dict(zip(CONTROLS, control_scores[:, rank-1].tolist(), strict=True))
                arm['rule'] = dict(rule, threshold=max(cutoffs.values()), control_thresholds=cutoffs)
            arms[name] = arm
        cases.append({'setting': asdict(setting), 'arms': arms})
    report = {'design_id': DESIGN, 'timestamp_utc': datetime.now(timezone.utc).isoformat(), 'phase': 'calibration only',
              'evidence': 'simulation', 'code_sha256': file_sha256(CODE), 'native_calibration_sha256': file_sha256('projection_calibration.py'),
              'numpy': np.__version__, 'specimens': SPECIMENS, 'fit_per_class': FIT_N,
              'cutoff_per_class': CUTOFF_N, 'cutoff_order_statistic_one_based': rank,
              'seed': {k: SEED[k] for k in ('fit', 'cutoff')}, 'cases': cases}
    return save_array_run(Path(root)/'calibration', 'raw.npz', arrays, report)


def wilson(success, n):
    z = 1.959963984540054
    p = success/n
    divisor = 1 + z*z/n
    center = (p + z*z/(2*n))/divisor
    half = z*np.sqrt(p*(1-p)/n + z*z/(4*n*n))/divisor
    return [float(max(0, center-half)), float(min(1, center+half))]


def result_record(calls, valid, target):
    n = len(calls)
    called = int(calls.sum())
    failed = int(np.count_nonzero(~valid))
    return {'trials': n, 'correct_A' if target else 'false_A': called, 'failed_readings': failed,
            'rate': called/n, 'rate_wilson95': wilson(called, n),
            'adverse_wilson95': wilson(called if target else called+failed, n)}


def passes(group):
    return (group['A']['rate_wilson95'][0] >= .80 and
            all(group[name]['adverse_wilson95'][1] <= .05 for name in CONTROLS))


def read(path, phase):
    manifest = json.loads((Path(path)/'manifest.json').read_text(encoding='utf-8'))
    if (manifest['design_id'] != DESIGN or manifest['phase'] != phase or manifest['code_sha256'] != file_sha256(CODE)
            or manifest['native_calibration_sha256'] != file_sha256('projection_calibration.py')
            or manifest['data_sha256'] != file_sha256(Path(path)/'raw.npz')):
        raise ValueError('invalid or incompatible study archive')
    return manifest


def evaluate(calibration_path, root):
    locked = read(calibration_path, 'calibration only')
    if [case['setting'] for case in locked['cases']] != [asdict(setting) for setting in settings()]:
        raise ValueError('calibration is missing required design cases')
    arrays, cases = {}, []
    for i, case in enumerate(locked['cases']):
        setting = Setting(**case['setting'])
        arms = {}
        for name, bands in ARMS.items():
            fit = case['arms'][name]
            outcomes = {}
            for j, specimen in enumerate(SPECIMENS):
                raw = observe(setting, bands, fit['plan'], i, j, 'holdout', HOLDOUT_N)
                arrays[f'{i}_{name}_{specimen}'] = raw
                attenuation, valid = attenuations(raw, fit['plan'], setting.ceiling)
                rule = fit['rule']
                if rule is None:
                    valid[:] = False
                    calls = np.zeros(len(valid), dtype=bool)
                else:
                    calls = valid & (scores(attenuation, rule) > rule['threshold'])
                outcomes[specimen] = result_record(calls, valid, specimen == 'A')
            arms[name] = {'outcomes': outcomes, 'passes': passes(outcomes)}
        eligible = [name for name in arms if arms[name]['passes']]
        cases.append({'setting': case['setting'], 'arms': arms, 'eligible': eligible})
    report = {'design_id': DESIGN, 'timestamp_utc': datetime.now(timezone.utc).isoformat(), 'phase': 'held-out evaluation',
              'evidence': 'simulation', 'code_sha256': file_sha256(CODE), 'native_calibration_sha256': file_sha256('projection_calibration.py'),
              'calibration_sha256': file_sha256(Path(calibration_path)/'manifest.json'), 'holdout_per_class': HOLDOUT_N,
              'seed': SEED['holdout'], 'cases': cases}
    return save_array_run(Path(root)/'evaluation', 'raw.npz', arrays, report)


def independent_rates(record, plan, ceiling):
    counts, peaks = np.moveaxis(record, -1, 0)
    mt, st, _ = plan['integration_per_band']
    sample = counts[:, :, 1]/st
    reference = (counts[:, :, 0]+counts[:, :, 2])/(2*mt)
    valid = ((sample > 0) & (reference > 0)).all(axis=1) & (peaks <= ceiling).all(axis=(1, 2))
    return np.log(reference[valid]/sample[valid]), valid


def audit_calibration(locked, raw):
    checked = 0
    assert locked['seed'] == {k: SEED[k] for k in ('fit', 'cutoff')}
    assert locked['cutoff_order_statistic_one_based'] == int(np.ceil(.99*(CUTOFF_N+1)))
    for i, case in enumerate(locked['cases']):
        for name, bands in ARMS.items():
            arm = case['arms'][name]
            expected = {}
            for stage, reps in (('fit', FIT_N), ('cutoff', CUTOFF_N)):
                values = raw[f'{i}_{name}_{stage}']
                assert values.shape == (len(SPECIMENS), reps, len(bands), 3, 2)
                decoded = [independent_rates(value, arm['plan'], case['setting']['ceiling']) for value in values]
                failures = [int(np.count_nonzero(~valid)) for _, valid in decoded]
                assert failures == arm['calibration_failures'][stage]
                expected[stage] = decoded
                checked += len(SPECIMENS)*reps
            rule = arm['rule']
            if any(sum(values) for values in arm['calibration_failures'].values()):
                assert rule is None
                continue
            recomputed = fit_rule(np.stack([value for value, _ in expected['fit']]))
            for field, value in recomputed.items():
                np.testing.assert_allclose(rule[field], value, rtol=0, atol=1e-10)
            cutoffs = []
            for specimen, (value, _) in zip(CONTROLS, expected['cutoff'][1:], strict=True):
                score = np.sort(scores(value, recomputed))[locked['cutoff_order_statistic_one_based']-1]
                np.testing.assert_allclose(rule['control_thresholds'][specimen], score, rtol=0, atol=1e-10)
                cutoffs.append(score)
            np.testing.assert_allclose(rule['threshold'], max(cutoffs), rtol=0, atol=1e-10)
    return checked


def audit(calibration_path, evaluation_path):
    locked = read(calibration_path, 'calibration only')
    held = read(evaluation_path, 'held-out evaluation')
    expected_set = [asdict(setting) for setting in settings()]
    assert [case['setting'] for case in locked['cases']] == [case['setting'] for case in held['cases']] == expected_set
    assert held['calibration_sha256'] == file_sha256(Path(calibration_path)/'manifest.json') and held['seed'] not in locked['seed'].values()
    with np.load(Path(calibration_path)/'raw.npz', allow_pickle=False) as raw:
        calibration_records = audit_calibration(locked, raw)
    checked = 0
    with np.load(Path(evaluation_path)/'raw.npz', allow_pickle=False) as raw:
        for i, (case, tested) in enumerate(zip(locked['cases'], held['cases'], strict=True)):
            for name in ARMS:
                plan, rule = (case['arms'][name][f] for f in ('plan', 'rule'))
                assert abs(sum(plan[k] for k in ('sample_integration', 'flat_integration', 'readout', 'insert_remove', 'switch'))-ELAPSED) < 1e-10
                for specimen in SPECIMENS:
                    trial = raw[f'{i}_{name}_{specimen}']
                    assert trial.shape == (HOLDOUT_N, len(ARMS[name]), 3, 2)
                    a, good = independent_rates(trial, plan, case['setting']['ceiling'])
                    calls = np.zeros(len(good), dtype=bool)
                    if rule is None:
                        good[:] = False
                    else:
                        individual = [a@direction-offset for direction, offset in zip(rule['directions'], rule['offsets'], strict=True)]
                        calls[good] = np.logical_and.reduce([x > rule['threshold'] for x in individual])
                    result = tested['arms'][name]['outcomes'][specimen]
                    assert result_record(calls, good, specimen=='A') == result
                    checked += len(calls)
                assert tested['arms'][name]['passes'] == passes(tested['arms'][name]['outcomes'])
            assert tested['eligible'] == [name for name in ARMS if tested['arms'][name]['passes']]
    assert checked == len(settings())*len(ARMS)*len(SPECIMENS)*HOLDOUT_N
    return {'audited_calibration_records': calibration_records, 'audited_holdout_trials': checked,
            'calibration_hash': held['calibration_sha256'], 'holdout_raw_hash': held['data_sha256']}


def export_summary(manifest, output):
    with Path(output).open('w', newline='', encoding='utf-8') as stream:
        writer = csv.writer(stream, lineterminator='\n')
        writer.writerow(('case', 'arm', 'specimen', 'trials', 'calls_A', 'failed', 'wilson_low', 'wilson_high',
                         'adverse_wilson_high', 'passes'))
        for case in manifest['cases']:
            for arm, result in case['arms'].items():
                for name, row in result['outcomes'].items():
                    writer.writerow((case['setting']['name'], arm, name, row['trials'], row.get('correct_A', row.get('false_A')),
                                     row['failed_readings'], *row['rate_wilson95'], row['adverse_wilson95'][1], result['passes']))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest='command', required=True)
    sub.add_parser('calibrate').add_argument('root', type=Path)
    ev = sub.add_parser('evaluate')
    ev.add_argument('calibration', type=Path)
    ev.add_argument('root', type=Path)
    ev.add_argument('--summary', type=Path)
    au = sub.add_parser('audit')
    au.add_argument('calibration', type=Path)
    au.add_argument('evaluation', type=Path)
    args = p.parse_args()
    if args.command == 'calibrate':
        print(calibration(args.root)[0])
    elif args.command == 'evaluate':
        path, manifest = evaluate(args.calibration, args.root)
        if args.summary:
            export_summary(manifest, args.summary)
        print(path)
    else:
        print(json.dumps(audit(args.calibration, args.evaluation), indent=2))


if __name__ == '__main__':
    main()
