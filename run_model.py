"""Run the final cooling-tower screening project.

From this directory, execute ``python main.py``. Keep the model modules
under ``src/cooling_tower`` small and focused so each closure is traceable.
"""
from pathlib import Path
import json
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))

from cooling_tower.design import run_project
from cooling_tower.validation import run_validation


def main() -> None:
    output = ROOT / "outputs"
    summary = run_project(output)
    validation = run_validation(ROOT / "data" / "r2_validation.csv", output)
    print("SY cooling-tower project finished")
    print(f"Corrugated reference outlet: "
          f"{summary['corrugated_pvc_reference']['outlet_water_C']:.2f} C")
    print(f"Miura best angle in sweep: {summary['miura_best_angle_deg']} deg")
    print(f"Miura nominal outlet: "
          f"{summary['miura_best_cooling_within_sweep']['outlet_water_C']:.2f} C")
    print(f"Target 32 C reached nominally: "
          f"{bool(summary['angles_reaching_32_nominal'])}")
    print(f"Miura outlet with conditional 80% wetting: "
          f"{summary['conditional_80_percent_outlet_water_C']:.2f} C")
    print(f"R-2 held-out outlet validation R^2: "
          f"{validation['metrics']['heldout_r_squared']:.5f}")
    print(f"All result files: {output}")


if __name__ == "__main__":
    main()
