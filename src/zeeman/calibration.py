import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from scipy.stats import chi2
from .config import GAUSSMETER_RESOLUTION_T, FIGURES, TABLES


def saturation(current, b0, b_sat, k):
    return b0 + b_sat * np.tanh(k * current)


def exponential(current, b0, amplitude, k):
    return b0 + amplitude * (1 - np.exp(-k * current))


def analyse_calibration(csv_path, make_plots=True):
    data = pd.read_csv(csv_path)
    columns = [c for c in data.columns if c.startswith("b") and c.endswith("_T")]
    if len(columns) < 2:
        raise ValueError("Expected repeated magnetic-field measurements in the input CSV.")
    current = data["current_A"].to_numpy(float)
    readings = data[columns].to_numpy(float)
    mean = readings.mean(axis=1)
    std = readings.std(axis=1, ddof=1)
    sem = std / np.sqrt(readings.shape[1])
    uncertainty = np.sqrt(sem**2 + (GAUSSMETER_RESOLUTION_T / np.sqrt(12))**2)

    tanh_params, tanh_cov = curve_fit(
        saturation, current, mean, p0=[0.006, 0.7, 0.15], sigma=uncertainty,
        absolute_sigma=True, maxfev=20000)
    exp_params, exp_cov = curve_fit(
        exponential, current, mean, p0=[0.006, 0.7, 0.2], sigma=uncertainty,
        absolute_sigma=True, maxfev=20000)
    residuals = mean - saturation(current, *tanh_params)
    dof = len(current) - len(tanh_params)
    chi_squared = np.sum((residuals / uncertainty)**2)

    summary = pd.DataFrame({
        "current_A": current, "mean_field_T": mean,
        "standard_deviation_T": std, "standard_error_T": sem,
        "combined_uncertainty_T": uncertainty,
        "tanh_fit_T": saturation(current, *tanh_params),
        "tanh_residual_T": residuals})
    TABLES.mkdir(parents=True, exist_ok=True)
    summary.to_csv(TABLES / "magnetic_field_calibration.csv", index=False)

    if make_plots:
        FIGURES.mkdir(parents=True, exist_ok=True)
        x = np.linspace(current.min(), current.max(), 400)
        fig, ax = plt.subplots(figsize=(7.2, 4.8))
        ax.errorbar(current, mean, yerr=uncertainty, fmt="o", capsize=3, label="Measured field")
        ax.plot(x, saturation(x, *tanh_params), label="Hyperbolic tangent fit")
        ax.plot(x, exponential(x, *exp_params), "--", label="Exponential comparison")
        ax.set(xlabel="Current (A)", ylabel="Magnetic field (T)", title="Magnetic-field calibration")
        ax.grid(alpha=0.25); ax.legend(); fig.tight_layout()
        fig.savefig(FIGURES / "magnetic_field_calibration.png", dpi=300); plt.close(fig)
        fig, ax = plt.subplots(figsize=(7.2, 3.8))
        ax.errorbar(current, residuals, yerr=uncertainty, fmt="o", capsize=3)
        ax.axhline(0, linestyle="--")
        ax.set(xlabel="Current (A)", ylabel="Residual (T)", title="Tanh-fit residuals")
        ax.grid(alpha=0.25); fig.tight_layout()
        fig.savefig(FIGURES / "calibration_residuals.png", dpi=300); plt.close(fig)

    return {"table": summary, "tanh_parameters": tanh_params,
            "tanh_uncertainties": np.sqrt(np.diag(tanh_cov)),
            "exponential_parameters": exp_params,
            "exponential_uncertainties": np.sqrt(np.diag(exp_cov)),
            "chi_squared": chi_squared, "degrees_of_freedom": dof,
            "reduced_chi_squared": chi_squared / dof,
            "p_value": chi2.sf(chi_squared, dof)}
