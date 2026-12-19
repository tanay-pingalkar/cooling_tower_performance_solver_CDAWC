"""Numerical checks and the explicit R-2 held-out experiment check.

Run with ``python test.py``. This script does not treat a Miura estimate as
experimentally validated. It checks conservation, both psychrometric gas
branches, and held-out predictions for the published redwood R-2 benchmark.
"""
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))

from cooling_tower.design import miura_for_angle, operating_point, run_project
from cooling_tower.psychrometrics import (gas_enthalpy, recover_gas_state,
                                          saturation_humidity_ratio)
from cooling_tower.thermal import solve_cda
from cooling_tower.transfer import estimate_transfer
from cooling_tower.validation import run_validation


def main() -> None:
    # Branch selection: unsaturated bulk gas and saturated gas carrying mist.
    p = 101300.0
    unsat_y = 0.010
    unsat_h = gas_enthalpy(25.0, unsat_y, p)
    unsat = recover_gas_state(unsat_h, unsat_y, p)
    assert unsat.branch == "unsaturated"
    assert abs(unsat.temperature_C - 25.0) < 1e-7

    saturated_y = saturation_humidity_ratio(25.0, p) + 0.002
    saturated_h = gas_enthalpy(25.0, saturated_y, p)
    saturated = recover_gas_state(saturated_h, saturated_y, p)
    assert saturated.branch == "saturated_with_mist"
    assert abs(saturated.temperature_C - 25.0) < 1e-6
    assert abs(saturated.mist_humidity - 0.002) < 1e-8

    # One representative Miura case checks ODE balances and proper conditions.
    op = operating_point()
    geom = miura_for_angle(75.0, op)
    closure = estimate_transfer(geom, op)
    thermal = solve_cda(op, closure.kya_kg_m3_s, samples=61)
    refined = solve_cda(op, closure.kya_kg_m3_s, samples=121)
    assert thermal.outlet_water_C < op.hot_water_C
    assert abs(thermal.mass_balance_residual_kg_m2_s) < 1e-7
    assert abs(thermal.energy_balance_residual_W_m2) < 1.0
    grid_difference = abs(thermal.outlet_water_C - refined.outlet_water_C)
    assert grid_difference < 0.01

    # Reproduce the published R-2 test through a train/hold-out split.
    validation = run_validation(ROOT / "data" / "r2_validation.csv",
                                ROOT / "outputs")
    metrics = validation["metrics"]
    assert metrics["training_runs"] == 30 and metrics["heldout_runs"] == 15
    assert metrics["heldout_r_squared"] > 0.90

    # Run the complete stated comparison and create report-ready results.
    summary = run_project(ROOT / "outputs")
    assert summary["angle_rows"] >= 60
    assert summary["required_cooling_duty_MW"] > 4.0

    subprocess.run([
        sys.executable, "-m", "unittest", "discover", "-s", str(ROOT / "geometry"),
        "-p", "test_geometry.py"], cwd=ROOT, check=True)

    print("Psychrometric branch checks: PASS")
    print("CDAWC water and energy conservation: PASS")
    print(f"Height-grid refinement (61 vs 121 nodes): "
          f"{grid_difference:.5f} C")
    print(f"Appendix F R-2 held-out: R^2={metrics['heldout_r_squared']:.5f}, "
          f"MAE={metrics['heldout_mae_C']:.3f} C, "
          f"RMSE={metrics['heldout_rmse_C']:.3f} C")
    print("\nHeld-out boundary conditions and measured/predicted water outlets")
    print("run | G | L | air DB/WB | water in | measured | predicted | error (all SI; temperatures C)")
    for row in validation["predictions"]:
        print(f"{row['run']:>3d} | {row['dry_air_flux_kg_m2_s']:.3f} | "
              f"{row['water_flux_kg_m2_s']:.3f} | "
              f"{row['air_dry_bulb_C']:.2f}/{row['air_wet_bulb_C']:.2f} | "
              f"{row['water_in_C']:.2f} | {row['water_out_measured_C']:.2f} | "
              f"{row['water_out_predicted_C']:.2f} | {row['prediction_error_C']:+.2f}")
    print("Miura target result: "
          f"{summary['miura_best_cooling_within_sweep']['outlet_water_C']:.2f} C "
          f"at {summary['miura_best_angle_deg']} deg (nominal); "
          f"32 C reached = {bool(summary['angles_reaching_32_nominal'])}")
    print("All checks passed. Outputs are in outputs/.")


if __name__ == "__main__":
    main()

