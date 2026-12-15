"""CSV/JSON input and output for light curves and reports."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np

from .models import LightCurve


def save_light_curve_csv(curve: LightCurve, path: str | Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["time_days", "flux", "flux_err"])
        for t, f, e in zip(curve.time_days, curve.flux, curve.flux_err):
            writer.writerow([f"{t:.8f}", f"{f:.8f}", f"{e:.8f}"])
    return path


def load_light_curve_csv(path: str | Path, label: str = "loaded") -> LightCurve:
    data = np.genfromtxt(path, delimiter=",", names=True)
    return LightCurve(
        time_days=data["time_days"], flux=data["flux"],
        flux_err=data["flux_err"], truth=None, label=label,
        meta={"synthetic": False, "source_file": str(path)},
    )


def save_json(payload: dict, path: str | Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, default=float) + "\n")
    return path


def load_json(path: str | Path) -> dict:
    return json.loads(Path(path).read_text())
