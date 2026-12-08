from pathlib import Path
import re
import pandas as pd


def read_two_column_scan(path):
    """Read a whitespace-, comma- or semicolon-separated angle/intensity scan."""
    data = pd.read_csv(path, sep=r"[\s,;]+", engine="python", header=None,
                       names=["angle_deg", "intensity"], usecols=[0, 1])
    data["angle_deg"] = pd.to_numeric(data["angle_deg"], errors="coerce")
    data["intensity"] = pd.to_numeric(data["intensity"], errors="coerce")
    data = data.dropna().sort_values("angle_deg")
    if data.empty:
        raise ValueError("No numerical angle/intensity data found in {}".format(path))
    return data


def current_from_filename(path):
    match = re.search(r"(\d+)A", Path(path).name)
    if match:
        return int(match.group(1))
    if "baseline" in Path(path).stem.lower():
        return 0
    raise ValueError("Could not identify current from {}".format(path))


def selected_peak_files(folder):
    return sorted(Path(folder).glob("Zeeman*A_Selected.csv"), key=current_from_filename)
