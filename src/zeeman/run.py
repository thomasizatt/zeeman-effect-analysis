import argparse
from .config import DATA, SELECTED_PEAKS, FIGURES, TABLES
from .calibration import analyse_calibration
from .splitting import analyse_splitting
from .spectra import plot_spectra


def main():
    parser = argparse.ArgumentParser(description="Analyse the cadmium Zeeman-effect experiment.")
    parser.add_argument("--no-plots", action="store_true", help="Calculate results without saving figures.")
    args = parser.parse_args()
    FIGURES.mkdir(parents=True, exist_ok=True)
    TABLES.mkdir(parents=True, exist_ok=True)
    calibration = analyse_calibration(DATA / "magnetic_field_measurements.csv", not args.no_plots)
    print("MAGNETIC-FIELD CALIBRATION")
    print("Tanh parameters (B0, Bsat, k):", calibration["tanh_parameters"])
    print("Parameter uncertainties:", calibration["tanh_uncertainties"])
    print("Reduced chi-squared:", calibration["reduced_chi_squared"])
    summary, fit = analyse_splitting(SELECTED_PEAKS, TABLES / "magnetic_field_calibration.csv", not args.no_plots)
    print("\nWAVELENGTH SPLITTING")
    print(summary.to_string(index=False))
    print("\nODR FIT AND BOHR MAGNETON")
    for key, value in fit.items():
        print("{}: {}".format(key, value))
    if not args.no_plots:
        plot_spectra()
    print("\nResults saved in outputs/.")


if __name__ == "__main__":
    main()
