"""Held-out validation using Simpson & Sherwood's 45-run R-2 data set.

The CDAWC ODE is not re-fitted for each held-out outlet. A single log-linear
transfer-coefficient closure is estimated from the training rows, while the
test rows are predicted from inlet conditions alone. This checks the solver
and the published benchmark case; it does not validate Miura geometry.
"""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from .constants import OperatingPoint
from .thermal import solve_cda

LB_H_FT2_TO_KG_M2_S = 0.45359237 / (3600.0 * 0.09290304)


def fahrenheit_to_celsius(value: float) -> float:
    return (float(value) - 32.0) * 5.0 / 9.0


def load_validation_data(path: str | Path) -> list[dict]:
    """Read Appendix-F R-2 input/observed outlet values and convert to SI."""
    with Path(path).open(newline="", encoding="utf-8-sig") as stream:
        rows = []
        for source in csv.DictReader(stream):
            rows.append({
                "run": int(source["run"]),
                "G": float(source["G_lb_h_ft2"]) * LB_H_FT2_TO_KG_M2_S,
                "L": float(source["L_lb_h_ft2"]) * LB_H_FT2_TO_KG_M2_S,
                "air": fahrenheit_to_celsius(source["air_in_F"]),
                "wb": fahrenheit_to_celsius(source["wetbulb_in_F"]),
                "tin": fahrenheit_to_celsius(source["water_in_F"]),
                "observed": fahrenheit_to_celsius(
                    source["water_out_measured_F"]),
            })
    return rows


def _features(row: dict) -> np.ndarray:
    """Small calibration model for ln(kYa), fitted on R-2 training runs."""
    return np.array([1.0, np.log(row["L"] / 1.5), np.log(row["G"] / 1.5),
                     (row["tin"] - 40.0) / 10.0,
                     (row["wb"] - 25.0) / 10.0])


def _benchmark_case(row: dict, samples: int = 45) -> OperatingPoint:
    """Create the minimal boundary-condition record for one benchmark run."""
    return OperatingPoint(
        water_flow_m3_h=row["L"] * 3600.0 / 1000.0,
        water_density_kg_m3=1000.0,
        hot_water_C=row["tin"],
        target_water_C=row["observed"],
        air_dry_bulb_C=row["air"],
        air_wet_bulb_C=row["wb"],
        pressure_Pa=101325.0,
        dry_air_flux_kg_m2_s=row["G"],
        fill_height_m=3.45 * 0.3048,
        plan_area_m2=1.0,
    )


def _predict(row: dict, kya: float, samples: int = 45) -> float:
    return solve_cda(_benchmark_case(row), kya, samples=samples,
                     tolerance=5e-5).outlet_water_C


def run_validation(data_path: str | Path, output_dir: str | Path,
                   samples: int = 45) -> dict:
    """Fit on runs 1/2 mod 3; report untouched every-third-run predictions."""
    rows = load_validation_data(data_path)
    training = [row for row in rows if row["run"] % 3 != 0]
    heldout = [row for row in rows if row["run"] % 3 == 0]
    fitted_kya = []
    for row in training:
        upper = 1.0
        while _predict(row, upper, samples) > row["observed"]:
            upper *= 1.5
            if upper > 20.0:
                raise RuntimeError(f"Could not fit kYa for training run {row['run']}")
        root = brentq(lambda k: _predict(row, k, samples) - row["observed"],
                      0.005, upper, xtol=5e-5)
        fitted_kya.append(root)
    beta = np.linalg.lstsq(
        np.vstack([_features(row) for row in training]),
        np.log(fitted_kya), rcond=None)[0]

    predictions = []
    for row in heldout:
        kya = float(np.exp(np.dot(_features(row), beta)))
        predicted = _predict(row, kya, samples)
        predictions.append({
            "run": row["run"], "water_flux_kg_m2_s": row["L"],
            "dry_air_flux_kg_m2_s": row["G"],
            "air_dry_bulb_C": row["air"], "air_wet_bulb_C": row["wb"],
            "water_in_C": row["tin"], "water_out_measured_C": row["observed"],
            "kya_fitted_from_training_only_kg_m3_s": kya,
            "water_out_predicted_C": predicted,
            "prediction_error_C": predicted - row["observed"],
        })
    observed = np.array([r["water_out_measured_C"] for r in predictions])
    predicted = np.array([r["water_out_predicted_C"] for r in predictions])
    residual = predicted - observed
    ss_total = float(np.sum((observed - observed.mean()) ** 2))
    metrics = {
        "dataset": "Simpson and Sherwood R-2, 45 runs (CDAWC paper Appendix F)",
        "training_runs": len(training), "heldout_runs": len(heldout),
        "heldout_mae_C": float(np.mean(np.abs(residual))),
        "heldout_rmse_C": float(np.sqrt(np.mean(residual**2))),
        "heldout_r_squared": float(1.0 - np.sum(residual**2) / ss_total),
        "calibration_coefficients_log_kya": [float(v) for v in beta],
        "warning": "R-2 is redwood slat fill; this validates the fitted benchmark model, not Miura transfer/pressure correlations.",
    }
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    if predictions:
        with (output / "r2_heldout_predictions.csv").open(
                "w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(predictions[0]))
            writer.writeheader()
            writer.writerows(predictions)
    (output / "r2_validation_metrics.json").write_text(
        json.dumps(metrics, indent=2), encoding="utf-8")
    return {"metrics": metrics, "predictions": predictions}
