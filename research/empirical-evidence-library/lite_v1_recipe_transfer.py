#!/usr/bin/env python3
"""
MPIT Empirical — POINT SCREEN (Model Sensitivity Analysis):
Transfer of Fixed A/B1/B2 Red 40 + Blue 1 Recipes from Recipe LED Example
(WP710A10LZGCK + WP710A10SEC/E + BPW34) to Lite v1 (WP710A10LZGCK + WP7113ID + BPW34),
holding recipes and 10 mm path fixed.

IMPORTANT CLASSIFICATION:
  - This script is a deterministic POINT SCREEN / model sensitivity analysis using
    published manufacturer and JECFA curves (installed Lite v1 responses are unmeasured).
  - It is NOT an equivalence test. Per PILOT_LOCK.md / research/timed_transmission/pilot.py,
    formal equivalence requires a fresh-session paired 90% Student-t confidence interval
    strictly inside the pooled within-class repeatability margin (+/- 1 SD_pooled) for
    both matches (A - B1 in green, A - B2 in red).
  - Stock-sharing distinction:
      * Pooled within-class repeatability margin (SD_pooled) combines independent stock CV
        (0.30% base), burette delivery SD (0.020 mL), and 50 mL flask fill SD (0.0085 mL).
      * Paired-difference SD (SD_diff = SD(A - B) across sessions) depends on whether A
        and B share the same working stock within each session:
          - Shared within-session working stock: common stock CV cancels nearly completely
            in A - B2 (12.89 vs 12.86 mL Blue 1), leaving delivery + flask errors only
            (SD_diff_shared < SD_pooled).
          - Independent working stocks per preparation/session: variances add
            (SD_diff_indep = sqrt(SD_A^2 + SD_B^2) = sqrt(2) * SD_pooled).

Curve & Trace Provenance (2 nm grid, 400..750 nm):
  1. Red 40 (Allura Red AC) & Blue 1 (Brilliant Blue FCF) water spectra:
     Vector-extracted (601 pts, 200..800 nm) from FAO JECFA Monographs 19, Table 1,
     pp. 120 & 122 (PDF pp. 131 & 133; https://www.tgdf.org.tr/wp-content/uploads/2016/12/INGR.pdf),
     scaled by reported water peak mass absorptivities 54.0 L/(g*cm) (@ 501 nm) and
     163.0 L/(g*cm) (@ 629 nm), converted via ln(10) to natural-log attenuation per (mg/L)
     for a 10.00 mm (1.000 cm) optical path.
  2. WP710A10LZGCK (green, Spec DSAN8285 Rev V.8B, 515 nm peak / 525 nm dom, 34-35 nm FWHM),
     WP710A10SEC/E (red example, Spec DSAL0538 Rev V.6A, 630 nm peak / 621 nm dom, 20 nm FWHM),
     and Vishay BPW34 (Doc 81521 Rev 2.1, Fig. 7):
     Digitized curves from origin/research/issue1-external-evidence/curves/.
  3. WP7113ID (Lite v1 red, Spec DSAF0012 Rev V.14A 2026-01-08, 627 nm typ peak / 617 nm dom,
     45 nm typ FWHM; vector plot p. 3 gives 625 nm peak / 44 nm FWHM):
     Vector-extracted directly from https://www.kingbrightusa.com/images/catalog/SPEC/WP7113ID.pdf.
"""

import math
import numpy as np
from scipy.stats import t as student_t

WL = np.arange(400.0, 751.0, 2.0)
K_RED40 = np.array([0.032115, 0.032563, 0.032975, 0.033357, 0.033738, 0.034105, 0.034498, 0.034885, 0.035284, 0.035689, 0.036063, 0.036409, 0.036732, 0.037043, 0.037327, 0.037632, 0.037978, 0.03842, 0.039013, 0.0398, 0.040819, 0.042096, 0.043641, 0.045505, 0.04764, 0.050013, 0.052631, 0.055469, 0.058521, 0.061679, 0.06493, 0.068231, 0.071649, 0.075134, 0.078667, 0.082217, 0.085788, 0.089465, 0.093182, 0.096878, 0.100539, 0.104132, 0.107736, 0.111137, 0.114207, 0.116949, 0.119303, 0.121265, 0.122746, 0.123753, 0.124256, 0.124317, 0.123961, 0.123242, 0.122242, 0.12103, 0.119654, 0.118167, 0.116622, 0.115082, 0.113534, 0.111915, 0.110175, 0.108336, 0.106302, 0.10401, 0.101395, 0.098405, 0.095059, 0.091342, 0.087221, 0.082625, 0.077643, 0.072378, 0.066906, 0.061226, 0.055418, 0.049678, 0.044119, 0.038823, 0.033771, 0.029156, 0.025032, 0.021382, 0.018155, 0.015335, 0.012898, 0.010826, 0.009064, 0.007577, 0.00631, 0.005247, 0.004353, 0.003636, 0.003022, 0.002511, 0.002089, 0.001748, 0.001463, 0.001235, 0.00104, 0.000873, 0.000741, 0.000637, 0.000551, 0.000472, 0.000416, 0.000365, 0.000328, 0.000289, 0.000272, 0.00025, 0.000223, 0.000214, 0.000201, 0.000191, 0.000174, 0.000168, 0.000165, 0.000163, 0.000145, 0.000151, 0.000152, 0.00014, 0.000129, 0.00014, 0.000133, 0.000125, 0.000133, 0.000133, 0.000126, 0.000119, 0.000121, 0.000125, 0.000113, 0.000115, 0.000123, 0.000111, 0.000122, 0.000112, 0.00011, 0.000121, 0.000112, 0.000113, 0.0001, 0.000108, 0.000102, 0.000105, 0.000104, 0.000106, 0.000105, 0.000106, 0.000107, 9.4e-05, 0.000104, 0.000107, 0.000101, 0.000104, 0.000109, 0.0001, 9.4e-05, 8.3e-05, 9.9e-05, 9.3e-05, 9.4e-05, 9e-05, 9.4e-05, 9e-05, 9.1e-05, 8.8e-05, 8.2e-05, 9.2e-05, 8.1e-05, 8.6e-05, 9e-05, 9.3e-05])
K_BLUE1 = np.array([0.043705, 0.046165, 0.048412, 0.050045, 0.050594, 0.049827, 0.047879, 0.044985, 0.041365, 0.03733, 0.033261, 0.02933, 0.025781, 0.022649, 0.019971, 0.01769, 0.015819, 0.014371, 0.013194, 0.012276, 0.011579, 0.011049, 0.010675, 0.010397, 0.01014, 0.009991, 0.009927, 0.009812, 0.009792, 0.009796, 0.00974, 0.009704, 0.009721, 0.009744, 0.009778, 0.00985, 0.009891, 0.009972, 0.010079, 0.010166, 0.010266, 0.010378, 0.010544, 0.010665, 0.010811, 0.011003, 0.011173, 0.011384, 0.011654, 0.011905, 0.01226, 0.01259, 0.012932, 0.013337, 0.0138, 0.014285, 0.014823, 0.015441, 0.01609, 0.016807, 0.017551, 0.018442, 0.019332, 0.020326, 0.02138, 0.022523, 0.02376, 0.025109, 0.02652, 0.028037, 0.029685, 0.031463, 0.033378, 0.035489, 0.037704, 0.040254, 0.043075, 0.046175, 0.049519, 0.053248, 0.05738, 0.06187, 0.066664, 0.071641, 0.076878, 0.082305, 0.087826, 0.093247, 0.098509, 0.103555, 0.108471, 0.113266, 0.117871, 0.122313, 0.126893, 0.131721, 0.136985, 0.142818, 0.149458, 0.157158, 0.166267, 0.176746, 0.188659, 0.201991, 0.217146, 0.233859, 0.251772, 0.270482, 0.289585, 0.308865, 0.327381, 0.34395, 0.357819, 0.368173, 0.374223, 0.37505, 0.370398, 0.360448, 0.345436, 0.325798, 0.302571, 0.277067, 0.250309, 0.223181, 0.196443, 0.171078, 0.14793, 0.127086, 0.108327, 0.091773, 0.077656, 0.065655, 0.055583, 0.047009, 0.039755, 0.033731, 0.028793, 0.024713, 0.02125, 0.018432, 0.01611, 0.014236, 0.012641, 0.011279, 0.010182, 0.009288, 0.008546, 0.007976, 0.007453, 0.00701, 0.006676, 0.006368, 0.006126, 0.005902, 0.00574, 0.005569, 0.005438, 0.00533, 0.005223, 0.005168, 0.005086, 0.005026, 0.004985, 0.004931, 0.00486, 0.004845, 0.004835, 0.004793, 0.004774, 0.004711, 0.004714, 0.004635, 0.00461, 0.004602, 0.004572, 0.004549])
LED_GREEN = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.01153, 0.01153, 0.01297, 0.01451, 0.01818, 0.02498, 0.03625, 0.04872, 0.0667, 0.09059, 0.11894, 0.15465, 0.19635, 0.24918, 0.30933, 0.37683, 0.45057, 0.52812, 0.60951, 0.69059, 0.76834, 0.84125, 0.90256, 0.95191, 0.98496, 0.99767, 0.99749, 0.98204, 0.94582, 0.89662, 0.83233, 0.76013, 0.68468, 0.60317, 0.52101, 0.44202, 0.36916, 0.30453, 0.24416, 0.19416, 0.15166, 0.11664, 0.08755, 0.06436, 0.04662, 0.03397, 0.02517, 0.01729, 0.0146, 0.01297, 0.01153, 0.01153, 0.01161, 0.01175, 0.01189, 0.01203, 0.01217, 0.0123, 0.01244, 0.01258, 0.01272, 0.01286, 0.013, 0.01314, 0.01328, 0.01342, 0.01356, 0.0137, 0.01384, 0.01398, 0.01411, 0.01425, 0.01439, 0.01453, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
LED_RED_EXAMPLE = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.00869, 0.00869, 0.01513, 0.01014, 0.01303, 0.02263, 0.04109, 0.07025, 0.11724, 0.18239, 0.27364, 0.38799, 0.51728, 0.65982, 0.79367, 0.90351, 0.97582, 1.0, 0.96932, 0.89147, 0.77706, 0.64182, 0.50296, 0.36981, 0.25742, 0.17247, 0.10839, 0.06565, 0.03784, 0.02094, 0.01257, 0.01014, 0.00869, 0.00869, 0.00869, 0.00869, 0.00869, 0.00869, 0.00869, 0.00869, 0.00869, 0.00869, 0.00869, 0.00869, 0.00869, 0.00869, 0.00869, 0.00869, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
LED_RED_LITE_V1 = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.008715, 0.011693, 0.0158, 0.021499, 0.028256, 0.037392, 0.048899, 0.063229, 0.080518, 0.101229, 0.126512, 0.155737, 0.189579, 0.228114, 0.272847, 0.321077, 0.372428, 0.42869, 0.489295, 0.552603, 0.616634, 0.680665, 0.743382, 0.803074, 0.855223, 0.905689, 0.944538, 0.975303, 0.99718, 0.999487, 0.998462, 0.997253, 0.974823, 0.943462, 0.902925, 0.854386, 0.797803, 0.741202, 0.680027, 0.615535, 0.548817, 0.486436, 0.42647, 0.370163, 0.31765, 0.269881, 0.22665, 0.188117, 0.153634, 0.125596, 0.100444, 0.080149, 0.062676, 0.048224, 0.037277, 0.027893, 0.021192, 0.015664, 0.011282, 0.008346, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
DET_BPW34 = np.array([0.04565, 0.04617, 0.04863, 0.05171, 0.05599, 0.05897, 0.06197, 0.06598, 0.06896, 0.07328, 0.07702, 0.08013, 0.0846, 0.08806, 0.09104, 0.09318, 0.09467, 0.10422, 0.11024, 0.11224, 0.11522, 0.11887, 0.12327, 0.12835, 0.13133, 0.13536, 0.13983, 0.1443, 0.14772, 0.15219, 0.15666, 0.16113, 0.1656, 0.17007, 0.17454, 0.1788, 0.18243, 0.1869, 0.19137, 0.19492, 0.20063, 0.20659, 0.2103, 0.21419, 0.21922, 0.22371, 0.22905, 0.23291, 0.23817, 0.24273, 0.24764, 0.25255, 0.2571, 0.26237, 0.26709, 0.27219, 0.2771, 0.2826, 0.28707, 0.29154, 0.29528, 0.30271, 0.30753, 0.31152, 0.31534, 0.31962, 0.32516, 0.32978, 0.33486, 0.33885, 0.34292, 0.34867, 0.35307, 0.35815, 0.36174, 0.36674, 0.37173, 0.3762, 0.38145, 0.38586, 0.38846, 0.39089, 0.4052, 0.40789, 0.41005, 0.41301, 0.41748, 0.42195, 0.4269, 0.43102, 0.4361, 0.44059, 0.44445, 0.44923, 0.45427, 0.45813, 0.46323, 0.4677, 0.47217, 0.47664, 0.48111, 0.48558, 0.4876, 0.48978, 0.50491, 0.50703, 0.50896, 0.51194, 0.51582, 0.52029, 0.52476, 0.52923, 0.5337, 0.53817, 0.54264, 0.54711, 0.55054, 0.55501, 0.55948, 0.56395, 0.56842, 0.57289, 0.57658, 0.58078, 0.58525, 0.58814, 0.5906, 0.5927, 0.60678, 0.60898, 0.61091, 0.61444, 0.61891, 0.62338, 0.62703, 0.63127, 0.63574, 0.64017, 0.64411, 0.64823, 0.65184, 0.65629, 0.65956, 0.66434, 0.66732, 0.6724, 0.67624, 0.68046, 0.68483, 0.68844, 0.6915, 0.6965, 0.70097, 0.70544, 0.70762, 0.71186, 0.71568, 0.71958, 0.72374, 0.7273, 0.73179, 0.7349, 0.73937, 0.74283, 0.74621, 0.75068, 0.75387, 0.75752, 0.76193, 0.76491, 0.76884, 0.77297, 0.77673, 0.78015, 0.78421, 0.78769])

# Fixed recipes: (Red 40 10.00 mg/L aliquot mL, Blue 1 2.00 mg/L aliquot mL) made to 50.00 mL, 10 mm path
RECIPES = {
    "LED-Example Adjusted": {"A": (5.94, 12.89), "B1": (5.07, 35.37), "B2": (16.82, 12.86)},
    "Narrowband (510/630)": {"A": (5.52, 11.32), "B1": (5.06, 30.87), "B2": (15.21, 11.29)},
}

SD_VOL_ML = 0.020
SD_FLASK_ML = 0.0085
STOCK_CV_BASE = 0.0030


def eval_band(v_r40, v_b1, W):
    c_r40 = v_r40 * 10.00 / 50.00
    c_b1 = v_b1 * 2.00 / 50.00
    T = np.exp(-(c_r40 * K_RED40 + c_b1 * K_BLUE1))
    t_eff = float(np.trapezoid(W * T, WL) / np.trapezoid(W, WL))
    return -math.log(t_eff), 100.0 * t_eff


def _partials(v_r40, v_b1, W):
    a0, _ = eval_band(v_r40, v_b1, W)
    eps = 1e-4
    da_dr = (eval_band(v_r40 * (1.0 + eps), v_b1, W)[0] - a0) / (v_r40 * eps)
    da_db = (eval_band(v_r40, v_b1 * (1.0 + eps), W)[0] - a0) / (v_b1 * eps)
    return da_dr, da_db


def within_class_sd(v_r40, v_b1, W, stock_cv=STOCK_CV_BASE):
    da_dr, da_db = _partials(v_r40, v_b1, W)
    var_r = (da_dr * v_r40 * stock_cv) ** 2 + (da_dr * SD_VOL_ML) ** 2
    var_b = (da_db * v_b1 * stock_cv) ** 2 + (da_db * SD_VOL_ML) ** 2
    var_f = ((da_dr * v_r40 + da_db * v_b1) * (SD_FLASK_ML / 50.00)) ** 2
    return math.sqrt(var_r + var_b + var_f)


def paired_diff_sds(vA, vB, W, stock_cv=STOCK_CV_BASE):
    """Return (sd_pooled_margin, sd_paired_shared_stock, sd_paired_indep_stock)."""
    da_drA, da_dbA = _partials(*vA, W)
    da_drB, da_dbB = _partials(*vB, W)
    sdA = within_class_sd(*vA, W, stock_cv)
    sdB = within_class_sd(*vB, W, stock_cv)
    sd_pooled = math.sqrt(0.5 * (sdA ** 2 + sdB ** 2))
    sd_indep = math.sqrt(sdA ** 2 + sdB ** 2)

    # Shared within-session working stock: common stock-CV term acts on (sens_A - sens_B)
    var_stock_shared = (
        ((da_drA * vA[0] - da_drB * vB[0]) * stock_cv) ** 2
        + ((da_dbA * vA[1] - da_dbB * vB[1]) * stock_cv) ** 2
    )
    var_vol_flask = (
        (da_drA * SD_VOL_ML) ** 2 + (da_dbA * SD_VOL_ML) ** 2
        + ((da_drA * vA[0] + da_dbA * vA[1]) * (SD_FLASK_ML / 50.00)) ** 2
        + (da_drB * SD_VOL_ML) ** 2 + (da_dbB * SD_VOL_ML) ** 2
        + ((da_drB * vB[0] + da_dbB * vB[1]) * (SD_FLASK_ML / 50.00)) ** 2
    )
    sd_shared = math.sqrt(var_stock_shared + var_vol_flask)
    return sd_pooled, sd_shared, sd_indep


def compute_transfer_table():
    W_g = LED_GREEN * DET_BPW34
    configs = [
        ("Recipe LED Example (SEC/E)", LED_RED_EXAMPLE * DET_BPW34),
        ("Lite v1 (WP7113ID)", LED_RED_LITE_V1 * DET_BPW34),
    ]
    rows = []
    for rname, rmap in RECIPES.items():
        for cname, W_r in configs:
            g = {k: eval_band(*v, W_g) for k, v in rmap.items()}
            r = {k: eval_band(*v, W_r) for k, v in rmap.items()}
            sd_g_pool, sd_g_sh, sd_g_ind = paired_diff_sds(rmap["A"], rmap["B1"], W_g)
            sd_r_pool, sd_r_sh, sd_r_ind = paired_diff_sds(rmap["A"], rmap["B2"], W_r)
            rows.append({
                "recipe": rname, "optics": cname, "match": "G (A-B1)",
                "resid_a_nat": g["A"][0] - g["B1"][0],
                "resid_pp": g["A"][1] - g["B1"][1],
                "pooled_margin": sd_g_pool,
                "paired_sd_shared_stock": sd_g_sh,
                "paired_sd_indep_stock": sd_g_ind,
                "point_screen_flag": "EXCEEDS" if abs(g["A"][0] - g["B1"][0]) > sd_g_pool else "PASS",
                "other_band_sep_a_nat": r["B1"][0] - r["A"][0],
                "other_band_sep_pp": r["A"][1] - r["B1"][1],
            })
            rows.append({
                "recipe": rname, "optics": cname, "match": "R (A-B2)",
                "resid_a_nat": r["A"][0] - r["B2"][0],
                "resid_pp": r["A"][1] - r["B2"][1],
                "pooled_margin": sd_r_pool,
                "paired_sd_shared_stock": sd_r_sh,
                "paired_sd_indep_stock": sd_r_ind,
                "point_screen_flag": "EXCEEDS" if abs(r["A"][0] - r["B2"][0]) > sd_r_pool else "PASS",
                "other_band_sep_a_nat": g["B2"][0] - g["A"][0],
                "other_band_sep_pp": g["A"][1] - g["B2"][1],
            })
    return rows


def main():
    rows = compute_transfer_table()
    print("POINT SCREEN — MODEL SENSITIVITY ONLY (Published Curves; NOT a Fresh-Session 90% Equivalence Test)")
    print("=" * 136)
    print(f"{'Recipe':20s} | {'Optics':26s} | {'Match':8s} | {'Resid a_nat':>11s} | {'Pooled Mgn':>10s} | {'PairSD(Sh)':>10s} | {'PairSD(In)':>10s} | {'Screen':>7s} | {'Other-Band Sep'}")
    print("-" * 136)
    for x in rows:
        print(
            f"{x['recipe']:20s} | {x['optics']:26s} | {x['match']:8s} | {x['resid_a_nat']:+11.6f} | "
            f"{x['pooled_margin']:10.6f} | {x['paired_sd_shared_stock']:10.6f} | {x['paired_sd_indep_stock']:10.6f} | "
            f"{x['point_screen_flag']:>7s} | {x['other_band_sep_a_nat']:+.4f} ({x['other_band_sep_pp']:+.2f} pp)"
        )
    # Illustrate workbook 90% paired CI requirement (n=6 sessions, t_{0.95, 5} = 2.015)
    t_crit = float(student_t.ppf(0.95, 5))
    r_lite = [x for x in rows if x["recipe"] == "LED-Example Adjusted" and x["optics"] == "Lite v1 (WP7113ID)" and x["match"] == "R (A-B2)"][0]
    hw_sh = t_crit * r_lite["paired_sd_shared_stock"] / math.sqrt(6)
    hw_in = t_crit * r_lite["paired_sd_indep_stock"] / math.sqrt(6)
    print(
        f"\nWorkbook Equivalence Note (n=6 sessions, t_0.95,df=5={t_crit:.3f}):\n"
        f"  Modeled A-B2 red diff = {r_lite['resid_a_nat']:+.6f} a_nat vs pooled margin +/-{r_lite['pooled_margin']:.6f}.\n"
        f"  Expected 90% paired CI half-width = +/-{hw_sh:.6f} (shared session stock) or +/-{hw_in:.6f} (independent stock).\n"
        f"  Even with zero bias, the 90% paired CI must lie strictly inside +/-{r_lite['pooled_margin']:.6f}; at {r_lite['resid_a_nat']:+.6f}\n"
        f"  the point estimate already sits outside the pooled margin under both stock-sharing assumptions."
    )


if __name__ == "__main__":
    main()
