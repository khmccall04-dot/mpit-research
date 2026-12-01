"""Versioned design for the regularization benchmark, independent of submissions."""

DESIGN_ID = 'mpit-regularization-v1'
DETECTORS = 64
SPECTRA = {'well_separated': ((0.045, 0.015), (0.020, 0.050)),
           'near_parallel': ((0.045, 0.015), (0.047, 0.017))}
CALIBRATION_PATTERN = ((1, -1), (-1, 1))
PHOTON_BUDGETS = (500, 2000, 20000)
CALIBRATION_OFFSETS = (-0.05, 0.0, 0.05)
RIDGE_STRENGTHS = (0.0, 0.01, 0.02, 0.05, 0.10, 0.20)
HOLDOUT_ARMS = ('band_1', 'band_2', 'two_bands', 'selected_ridge')
PHANTOMS = {
    'development_1': ((-10, -4, 9, 0), (11, 4, 7, 1), (2, 16, 4, 1)),
    'development_2': ((-13, 12, 6, 0), (10, 10, 6, 1), (-8, -13, 7, 1), (14, -12, 5, 0)),
    'holdout_1': ((-16, -8, 5, 0), (-3, 8, 8, 1), (14, -7, 9, 0)),
    'holdout_2': ((-10, 8, 11, 1), (11, -8, 10, 0), (-13, -14, 5, 0)),
}
DEVELOPMENT_SEEDS = tuple(range(7001, 7007))
HOLDOUT_SEEDS = tuple(range(8101, 8107))
SEEDS = {'development': DEVELOPMENT_SEEDS, 'holdout': HOLDOUT_SEEDS}
SPLIT_PHANTOMS = {'development': ('development_1', 'development_2'), 'holdout': ('holdout_1', 'holdout_2')}
