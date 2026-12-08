import matplotlib.pyplot as plt
from .io import read_two_column_scan
from .config import RAW_SPECTRA, FIGURES


def plot_spectra(currents=(0, 4, 5, 10)):
    FIGURES.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(2, 2, figsize=(10, 7))
    for ax, current in zip(axes.flat, currents):
        filename = "Baseline_Zeeman.txt" if current == 0 else "Zeeman{}A.txt".format(current)
        data = read_two_column_scan(RAW_SPECTRA / filename)
        ax.plot(data["angle_deg"], data["intensity"], linewidth=0.9)
        ax.set(title="{} A".format(current), xlabel="Angle (degrees)", ylabel="Intensity (%)")
        ax.grid(alpha=0.2)
    fig.suptitle("Cadmium intensity scans at selected currents")
    fig.tight_layout()
    fig.savefig(FIGURES / "representative_spectra.png", dpi=300)
    plt.close(fig)
