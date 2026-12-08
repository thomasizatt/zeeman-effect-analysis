# Zeeman Effect: Experimental Data Analysis

Python analysis of an undergraduate laboratory experiment investigating the normal Zeeman effect in cadmium. The project calibrates the electromagnet, converts Fabry–Pérot peak positions into wavelength splittings, fits the splitting against the measured magnetic field, and estimates the Bohr magneton.

## Experiment and analysis

The experiment measures the splitting of a cadmium spectral line near **643.9075 nm** in an applied magnetic field. Angular peak positions are converted into wavelength shifts using the Fabry–Pérot etalon relation.

The analysis includes:

- Repeated gaussmeter measurements and a hyperbolic-tangent saturation fit.
- An exponential model for comparison with the saturation fit.
- Weighted averages of wavelength splitting from consecutive three-peak groups.
- Propagation of angular and reference-wavelength uncertainties.
- Orthogonal distance regression (ODR), accounting for uncertainty in both axes.
- An experimental estimate of the Bohr magneton and comparison with its accepted value.

## Repository structure

```text
zeeman-effect-analysis/
├── data/
│   ├── raw_spectra/                 # Original angle-intensity scans
│   ├── selected_peaks/              # Selected fitted peak positions
│   ├── calibration_spectra/         # Original calibration scans
│   ├── gas_lamp/                    # Cadmium lamp reference scan
│   └── magnetic_field_measurements.csv
├── docs/
│   └── experimental_report.pdf
├── outputs/
│   ├── figures/                     # Generated plots
│   └── tables/                      # Generated result tables
├── src/zeeman/                      # Reusable analysis modules
├── pyproject.toml
└── requirements.txt
```

## Installation

Python 3.10 or later is recommended.

```bash
git clone https://github.com/YOUR-USERNAME/zeeman-effect-analysis.git
cd zeeman-effect-analysis
python -m venv .venv
```

Activate the environment:

**Windows PowerShell**

```powershell
.venv\Scripts\Activate.ps1
```

**macOS / Linux**

```bash
source .venv/bin/activate
```

Install the dependencies and project:

```bash
python -m pip install --upgrade pip
pip install -e .
```

## Run the analysis

From the repository root:

```bash
zeeman-analysis
```

Or run the module directly:

```bash
python -m zeeman.run
```

To calculate numerical results without generating figures:

```bash
python -m zeeman.run --no-plots
```

Generated tables are saved in `outputs/tables/`; plots are saved in `outputs/figures/`.

## Main outputs

| File | Contents |
|---|---|
| `magnetic_field_calibration.csv` | Mean field, uncertainties, fitted field and residual at each current |
| `wavelength_splitting_summary.csv` | Mean wavelength splitting and uncertainty for each current |
| `individual_peak_splittings.csv` | Splitting calculated from each selected outer peak |
| `odr_and_bohr_magneton_results.csv` | ODR fit parameters and inferred Bohr magneton |

## Data and reproducibility notes

- `data/raw_spectra/` contains the original measured intensity-angle scans. The plotting routine displays the measurements without smoothing or baseline subtraction.
- `data/selected_peaks/` contains fitted peak positions and uncertainties from the original peak-selection stage. This repository uses those supplied peak fits; it does **not** claim to repeat peak fitting from the raw scans.
- The splitting-versus-field fit uses directly measured magnetic fields and their uncertainties, not fields predicted by the saturation model.
- The reference wavelength, refractive index, and other constants are centralised in `src/zeeman/config.py`.
- Absolute file paths embedded in the original selected-peak CSV metadata have been replaced with file names to make the project portable and avoid publishing a local directory path.

The analysis scripts use paths relative to the repository, so no personal computer paths need to be edited.

**Calibration fit caveat:** with the uncertainty model currently included (repeatability of five readings combined with a 0.001 T meter resolution), the tanh calibration fit gives a reduced chi-squared of approximately 55.9. This indicates that the residual scatter is substantially larger than the stated point uncertainties. The code reports this rather than hiding it; review the calibration uncertainty model and systematic effects before treating the fit parameter uncertainties as definitive.

## Experimental report

The accompanying laboratory report is included at [`docs/experimental_report.pdf`](docs/experimental_report.pdf).

## Licence

No licence is included. Confirm that redistribution of the report and experimental data is permitted before adding an open-source licence.
