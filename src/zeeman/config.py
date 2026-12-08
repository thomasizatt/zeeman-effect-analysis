from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
RAW_SPECTRA = DATA / "raw_spectra"
SELECTED_PEAKS = DATA / "selected_peaks"
OUTPUTS = ROOT / "outputs"
FIGURES = OUTPUTS / "figures"
TABLES = OUTPUTS / "tables"

# Constants and experimental inputs used in the submitted analysis.
REFERENCE_WAVELENGTH_M = 643.9075e-9
REFERENCE_WAVELENGTH_UNCERTAINTY_M = (0.00005 / (3 ** 0.5)) * 1e-9
ETALON_REFRACTIVE_INDEX = 1.46
GAUSSMETER_RESOLUTION_T = 0.001
PLANCK_CONSTANT = 6.62607015e-34
SPEED_OF_LIGHT = 299792458
ACCEPTED_BOHR_MAGNETON = 9.2740100657e-24
