import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import odr
from .config import (REFERENCE_WAVELENGTH_M, REFERENCE_WAVELENGTH_UNCERTAINTY_M,
                     ETALON_REFRACTIVE_INDEX, PLANCK_CONSTANT, SPEED_OF_LIGHT,
                     ACCEPTED_BOHR_MAGNETON, FIGURES, TABLES)
from .io import selected_peak_files, current_from_filename


def wavelength_shift(alpha1_deg, alpha0_deg):
    """Convert two etalon angles into a wavelength shift and derivatives."""
    a1, a0 = np.deg2rad(abs(alpha1_deg)), np.deg2rad(alpha0_deg)
    n = ETALON_REFRACTIVE_INDEX
    q1, q0 = n**2 - np.sin(a1)**2, n**2 - np.sin(a0)**2
    if q1 <= 0 or q0 <= 0:
        raise ValueError("The supplied angles produce a non-physical etalon expression.")
    delta = REFERENCE_WAVELENGTH_M * (np.sqrt(q1 / q0) - 1)
    d1 = -REFERENCE_WAVELENGTH_M * np.sin(2*a1) / (2*np.sqrt(q0*q1))
    d0 = REFERENCE_WAVELENGTH_M * np.sin(2*a0) * np.sqrt(q1) / (2*q0**1.5)
    dlambda = delta / REFERENCE_WAVELENGTH_M
    return delta, d1, d0, dlambda


def process_peak_file(path):
    data = pd.read_csv(path)
    required = ["Peak Angle (degrees)", "Total Error (degrees)"]
    missing = [column for column in required if column not in data.columns]
    if missing:
        raise ValueError("{} is missing required columns {}".format(path.name, missing))
    current = current_from_filename(path)
    pair_rows, values, errors = [], [], []
    complete_rows = len(data) - len(data) % 3
    for start in range(0, complete_rows, 3):
        left, centre, right = [data.iloc[start + i] for i in range(3)]
        a0 = float(centre["Peak Angle (degrees)"])
        e0 = np.deg2rad(abs(float(centre["Total Error (degrees)"])))
        side_results = []
        for side, peak in (("left", left), ("right", right)):
            a1 = abs(float(peak["Peak Angle (degrees)"]))
            e1 = np.deg2rad(abs(float(peak["Total Error (degrees)"])))
            delta, d1, d0, _ = wavelength_shift(a1, a0)
            sign = np.sign(delta) or 1
            side_results.append((abs(delta), sign, d1, d0, e1))
            pair_rows.append({"triplet": start // 3 + 1, "side": side,
                              "outer_angle_deg": a1, "centre_angle_deg": a0,
                              "wavelength_splitting_m": abs(delta)})
        (vl, sl, d1l, d0l, e1l), (vr, sr, d1r, d0r, e1r) = side_results
        values.append((vl + vr) / 2)
        # The central peak is shared, so its uncertainty is propagated once.
        errors.append(np.sqrt((sl*d1l*e1l/2)**2 + (sr*d1r*e1r/2)**2
                              + ((sl*d0l + sr*d0r)*e0/2)**2))

    values, errors = np.asarray(values), np.asarray(errors)
    valid = np.isfinite(values) & np.isfinite(errors) & (errors > 0)
    values, errors = values[valid], errors[valid]
    if len(values) == 0:
        raise ValueError("No valid complete peak triplets in {}".format(path.name))
    weights = 1 / errors**2
    mean = np.sum(weights * values) / np.sum(weights)
    angular_error = np.sqrt(1 / np.sum(weights))
    reduced_chi = np.nan
    if len(values) > 1:
        reduced_chi = np.sum(weights * (values - mean)**2) / (len(values) - 1)
        if reduced_chi > 1:
            angular_error *= np.sqrt(reduced_chi)
    wavelength_error = abs(mean / REFERENCE_WAVELENGTH_M) * REFERENCE_WAVELENGTH_UNCERTAINTY_M
    result = {"current_A": current, "number_of_triplets": len(values),
              "number_of_pairs": 2 * len(values), "mean_splitting_m": mean,
              "angular_uncertainty_m": angular_error,
              "reference_wavelength_uncertainty_m": wavelength_error,
              "total_uncertainty_m": np.hypot(angular_error, wavelength_error),
              "reduced_chi_squared": reduced_chi}
    return result, pd.DataFrame(pair_rows)


def analyse_splitting(peak_folder, calibration_table, make_plots=True):
    results, pair_tables = [], []
    for path in selected_peak_files(peak_folder):
        result, pairs = process_peak_file(path)
        results.append(result)
        pair_tables.append(pairs.assign(current_A=result["current_A"]))
    if not results:
        raise FileNotFoundError("No selected Zeeman peak CSV files found in {}".format(peak_folder))
    summary = pd.DataFrame(results).sort_values("current_A")
    fields = pd.read_csv(calibration_table).set_index("current_A")
    summary["magnetic_field_T"] = summary["current_A"].map(fields["mean_field_T"])
    summary["magnetic_field_uncertainty_T"] = summary["current_A"].map(fields["combined_uncertainty_T"])
    summary = summary.dropna(subset=["magnetic_field_T", "magnetic_field_uncertainty_T"])
    TABLES.mkdir(parents=True, exist_ok=True)
    summary.to_csv(TABLES / "wavelength_splitting_summary.csv", index=False)
    pd.concat(pair_tables, ignore_index=True).to_csv(TABLES / "individual_peak_splittings.csv", index=False)

    x = summary["magnetic_field_T"].to_numpy()
    y = summary["mean_splitting_m"].to_numpy() / 1e-12
    sx = summary["magnetic_field_uncertainty_T"].to_numpy()
    sy = summary["total_uncertainty_m"].to_numpy() / 1e-12
    if len(x) < 2:
        raise ValueError("At least two matched current settings are required for ODR.")
    model = odr.Model(lambda beta, field: beta[0] * field + beta[1])
    fit = odr.ODR(odr.RealData(x, y, sx=sx, sy=sy), model, beta0=np.polyfit(x, y, 1)).run()
    slope, intercept = fit.beta
    slope_error, intercept_error = fit.sd_beta
    factor = PLANCK_CONSTANT * SPEED_OF_LIGHT / REFERENCE_WAVELENGTH_M**2
    mu = factor * abs(slope) * 1e-12
    mu_slope_error = factor * slope_error * 1e-12
    mu_wavelength_error = 2 * mu * REFERENCE_WAVELENGTH_UNCERTAINTY_M / REFERENCE_WAVELENGTH_M
    mu_error = np.hypot(mu_slope_error, mu_wavelength_error)
    fit_summary = {"slope_10_minus_12_m_per_T": slope, "slope_uncertainty": slope_error,
                   "intercept_10_minus_12_m": intercept, "intercept_uncertainty": intercept_error,
                   "reduced_chi_squared": fit.res_var, "bohr_magneton_J_per_T": mu,
                   "bohr_magneton_uncertainty_J_per_T": mu_error,
                   "accepted_bohr_magneton_J_per_T": ACCEPTED_BOHR_MAGNETON,
                   "percentage_difference": 100 * abs(mu - ACCEPTED_BOHR_MAGNETON) / ACCEPTED_BOHR_MAGNETON}
    pd.DataFrame([fit_summary]).to_csv(TABLES / "odr_and_bohr_magneton_results.csv", index=False)

    if make_plots:
        FIGURES.mkdir(parents=True, exist_ok=True)
        xx = np.linspace(x.min(), x.max(), 250)
        fig, ax = plt.subplots(figsize=(7.2, 4.8))
        ax.errorbar(x, y, xerr=sx, yerr=sy, fmt="o", capsize=3, label="Measurements")
        ax.plot(xx, slope * xx + intercept, label="ODR linear fit")
        ax.set(xlabel="Magnetic field (T)", ylabel=r"Wavelength splitting ($10^{-12}$ m)",
               title="Zeeman splitting against measured magnetic field")
        ax.grid(alpha=0.25); ax.legend(); fig.tight_layout()
        fig.savefig(FIGURES / "zeeman_splitting_vs_field.png", dpi=300); plt.close(fig)
    return summary, fit_summary
