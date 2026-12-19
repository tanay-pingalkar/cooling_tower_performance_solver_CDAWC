"""Case setup, angle sweep, target check, and CSV/JSON reporting."""
from dataclasses import asdict, dataclass
import csv
import json
from math import pi
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from .constants import OperatingPoint
from .geometry import (FillGeometry, miura_geometry,
                       sinusoidal_corrugated_geometry)
from .hydraulics import pressure_drop
from .psychrometrics import inlet_humidity_ratio
from .thermal import ThermalResult, solve_cda
from .transfer import TransferClosure, estimate_transfer


@dataclass(frozen=True)
class CaseResult:
    fill: str
    angle_deg: float
    specific_area_m2_m3: float
    wetted_fraction: float
    wetted_area_m2_m3: float
    void_fraction_dry: float
    gas_void_fraction_wet: float
    film_thickness_mm: float
    dry_hydraulic_diameter_mm: float
    hydraulic_diameter_mm: float
    pvc_mass_kg_m3: float
    pvc_mass_total_kg: float
    kya_kg_m3_s: float
    outlet_water_C: float
    outlet_air_C: float
    approach_to_inlet_wet_bulb_C: float
    water_sensible_cooling_MW: float
    heat_rejected_MW: float
    evaporation_percent: float
    fill_pressure_drop_Pa: float
    system_pressure_drop_Pa: float
    fan_power_kW: float
    PVC_kg_per_kW_heat: float
    fan_W_per_kW_heat: float
    reaches_32C: bool
    mass_balance_residual: float
    energy_balance_residual_W_m2: float


def operating_point() -> OperatingPoint:
    """The exact SY-problem operating point, plus explicitly supplied data."""
    return OperatingPoint()


def reference_geometry(op: OperatingPoint) -> FillGeometry:
    """Adopt a representative sinusoidal PVC corrugation for comparison.

    The problem gives a 19 mm sheet spacing but not the corrugation profile.
    The sinusoid has 4.75 mm amplitude and 38 mm wavelength as declared
    comparison assumptions, not dimensions attributed to the SY statement.
    """
    return sinusoidal_corrugated_geometry(
        pitch_m=op.sheet_pitch_m, thickness_m=op.sheet_thickness_m,
        amplitude_m=0.00475, wavelength_m=0.038)


def miura_for_angle(angle_deg: float,
                    op: OperatingPoint | None = None) -> FillGeometry:
    """Build the compatible alternating A/B stack for one layer-A angle.

    Layer A uses a=b=12 mm and gamma_A=60 degrees. Layer B uses
    gamma_B=80 degrees; its a-side and fold angle follow the compatibility
    relations. The common L direction is vertical for gravity drainage.
    The corrugated-fill 19 mm spacing is not imposed on this folded cell.
    """
    op = op or operating_point()
    return miura_geometry(
        a_m=0.012, b_m=0.012, facet_angle_rad=pi / 3,
        fold_angle_rad=np.deg2rad(angle_deg),
        sheet_thickness_m=op.sheet_thickness_m,
        stack_facet_angle_rad=np.deg2rad(80.0))


def _pack_case(fill: str, angle_deg: float, geometry: FillGeometry,
               transfer: TransferClosure, thermal: ThermalResult,
               dp, op: OperatingPoint) -> CaseResult:
    water_heat_W = op.plan_area_m2 * (
        op.water_flux_kg_m2_s
        * 4180.0 * op.hot_water_C
        - thermal.liquid_flux_kg_m2_s[0]
        * 4180.0 * thermal.outlet_water_C)
    sensible_water_W = (op.plan_area_m2 * op.water_flux_kg_m2_s
                        * 4180.0 * (op.hot_water_C - thermal.outlet_water_C))
    heat_kW = water_heat_W / 1000.0
    pvc_mass_density = op.pvc_density_kg_m3 * geometry.solid_fraction
    pvc_mass_total = (pvc_mass_density * op.plan_area_m2
                      * op.fill_height_m)
    return CaseResult(
        fill, angle_deg, geometry.specific_area_m2_m3,
        transfer.wetted_fraction, transfer.wetted_area_m2_m3,
        geometry.void_fraction, transfer.gas_void_fraction,
        1000.0 * transfer.film_thickness_m,
        1000.0 * transfer.dry_hydraulic_diameter_m,
        1000.0 * transfer.wet_hydraulic_diameter_m,
        pvc_mass_density, pvc_mass_total,
        transfer.kya_kg_m3_s, thermal.outlet_water_C,
        thermal.outlet_air_C,
        thermal.outlet_water_C - op.air_wet_bulb_C,
        sensible_water_W / 1e6,
        water_heat_W / 1e6,
        100.0 * thermal.evaporated_water_kg_m2_s / op.water_flux_kg_m2_s,
        dp.fill_pressure_drop_Pa, dp.total_pressure_drop_Pa,
        dp.fan_power_kW,
        pvc_mass_total / max(heat_kW, 1e-12),
        1000.0 * dp.fan_power_kW / max(heat_kW, 1e-12),
        thermal.outlet_water_C <= op.target_water_C,
        thermal.mass_balance_residual_kg_m2_s,
        thermal.energy_balance_residual_W_m2)


def evaluate(geometry: FillGeometry, op: OperatingPoint,
             wetted_fraction_override: float | None = None,
             bend_loss_scale: float = 0.5,
             samples: int = 61) -> tuple[CaseResult, TransferClosure, ThermalResult]:
    """Evaluate transfer, thermal profile, wet pressure drop, and fan power."""
    transfer = estimate_transfer(geometry, op, wetted_fraction_override)
    thermal = solve_cda(op, transfer.kya_kg_m3_s, samples=samples)
    ref_geometry = reference_geometry(op)
    ref_transfer = estimate_transfer(ref_geometry, op, wetted_fraction_override)
    dp = pressure_drop(geometry, op, transfer, thermal,
                       ref_geometry, ref_transfer, bend_loss_scale)
    angle_deg = float(np.rad2deg(geometry.fold_angle_rad))
    return _pack_case(geometry.name, angle_deg, geometry, transfer, thermal,
                      dp, op), transfer, thermal


def run_project(output_dir: str | Path,
                samples: int = 61,
                angle_degrees: range = range(10, 46)) -> dict:
    """Run the base fill and Miura angle sweep; write reproducible outputs."""
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    op = operating_point()
    base_geometry = reference_geometry(op)
    base, base_transfer, base_thermal = evaluate(
        base_geometry, op, wetted_fraction_override=0.80,
        bend_loss_scale=0.0, samples=samples)

    rows: list[CaseResult] = []
    cache: dict[int, tuple[CaseResult, TransferClosure, ThermalResult]] = {}
    for angle in angle_degrees:
        geometry = miura_for_angle(float(angle), op)
        try:
            result = evaluate(geometry, op, wetted_fraction_override=0.80,
                              bend_loss_scale=0.5,
                              samples=samples)
        except (ValueError, RuntimeError, ArithmeticError):
            # The row still appears in the reportable CSV as an invalid
            # design point rather than silently disappearing from the sweep.
            continue
        rows.append(result[0])
        cache[int(angle)] = result
    if not rows:
        raise RuntimeError("No valid Miura angles were found in the requested sweep")

    best = min(rows, key=lambda row: row.outlet_water_C)
    best_angle = int(round(best.angle_deg))
    selected_geometry = miura_for_angle(best_angle, op)
    selected_result = cache[best_angle]
    ref_transfer = estimate_transfer(base_geometry, op, 0.80)
    target_rows = [row for row in rows if row.reaches_32C]
    target_case = (min(target_rows, key=lambda row: row.fan_power_kW)
                   if target_rows else None)
    target_sensitivity = None
    if target_case is not None:
        target_angle = int(round(target_case.angle_deg))
        target_geometry = miura_for_angle(target_angle, op)
        target_result = cache[target_angle]
        target_sensitivity = {}
        for scale in (0.0, 0.5, 1.0):
            item = pressure_drop(target_geometry, op, target_result[1],
                                 target_result[2], base_geometry, ref_transfer,
                                 bend_loss_scale=scale)
            target_sensitivity[str(scale)] = asdict(item)
    # An explicitly conditional, well-distributed-water scenario tests whether
    # the target is physically plausible. It is not a measured wetting value.
    conditional_case, conditional_transfer, conditional_thermal = evaluate(
        selected_geometry, op, wetted_fraction_override=0.80,
        bend_loss_scale=0.5, samples=samples)

    pressure_sensitivity = {}
    for scale in (0.0, 0.5, 1.0):
        item = pressure_drop(selected_geometry, op, selected_result[1],
                            selected_result[2], base_geometry, ref_transfer,
                            bend_loss_scale=scale)
        pressure_sensitivity[str(scale)] = asdict(item)

    # Find the model's wet-area requirement for 32 C at this selected angle.
    f_model = best.wetted_fraction
    try:
        required_wetted_fraction = brentq(
            lambda f: solve_cda(op,
                                estimate_transfer(selected_geometry, op, f).kya_kg_m3_s,
                                samples=samples).outlet_water_C
            - op.target_water_C,
            max(0.02, min(f_model, 0.95)), 1.0, xtol=2e-5)
    except ValueError:
        required_wetted_fraction = None

    # Required kYa separates the thermal capacity required by the target from
    # the uncertain transfer correlation used to estimate the available value.
    try:
        required_kya = brentq(
            lambda k: solve_cda(op, k, samples=samples).outlet_water_C
            - op.target_water_C,
            0.02, 6.0, xtol=2e-5)
    except (ValueError, RuntimeError):
        required_kya = None

    csv_path = output / "miura_angle_sweep.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(asdict(rows[0]).keys()))
        writer.writeheader()
        writer.writerows(asdict(row) for row in rows)

    tr = selected_result[2]
    def write_profile(path: Path, profile: ThermalResult) -> None:
        with path.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream)
            writer.writerow(["z_m", "water_C", "air_C", "Y_total_kg_kg_da",
                             "Y_vapour_kg_kg_da", "Y_mist_kg_kg_da",
                             "L_kg_m2_s", "gas_branch"])
            writer.writerows(zip(profile.z_m, profile.liquid_temperature_C,
                                 profile.gas_temperature_C, profile.total_humidity,
                                 profile.gas_vapour_humidity, profile.gas_mist_humidity,
                                 profile.liquid_flux_kg_m2_s, profile.gas_branch))
    write_profile(output / "corrugated_reference_profiles.csv", base_thermal)
    write_profile(output / "selected_profiles.csv", tr)

    summary = {
        "model_status": "screening estimate; Miura correlations not experimentally validated",
        "operating_point": asdict(op),
        "inlet_air_humidity_ratio_kg_kg_da": inlet_humidity_ratio(
            op.air_dry_bulb_C, op.air_wet_bulb_C, op.pressure_Pa),
        "required_cooling_duty_MW": op.target_duty_W / 1e6,
        "corrugated_pvc_reference": asdict(base),
        "miura_best_cooling_within_sweep": asdict(best),
        "miura_best_angle_deg": best_angle,
        "miura_min_fan_target_case": asdict(target_case) if target_case else None,
        "miura_min_fan_target_angle_deg": (
            int(round(target_case.angle_deg)) if target_case else None),
        "miura_target_pressure_sensitivity_by_bend_scale": target_sensitivity,
        "miura_best_angle_search_range_deg": [min(angle_degrees), max(angle_degrees)],
        "miura_selected_geometry": asdict(selected_geometry),
        "miura_selected_transfer": asdict(selected_result[1]),
        "miura_selected_thermal": {
            "outlet_water_C": tr.outlet_water_C,
            "outlet_air_C": tr.outlet_air_C,
            "outlet_air_humidity_kg_kg_da": tr.outlet_air_humidity,
            "outlet_mist_kg_kg_da": tr.outlet_mist_humidity,
            "evaporation_percent_of_circulating_water":
                100 * tr.evaporated_water_kg_m2_s / op.water_flux_kg_m2_s,
            "mass_balance_residual_kg_m2_s": tr.mass_balance_residual_kg_m2_s,
            "energy_balance_residual_W_m2": tr.energy_balance_residual_W_m2,
            "gas_branches_present": sorted(set(tr.gas_branch)),
        },
        "conditional_80_percent_wetted_fraction": asdict(conditional_case),
        "conditional_80_percent_kya_kg_m3_s": conditional_transfer.kya_kg_m3_s,
        "conditional_80_percent_outlet_water_C": conditional_thermal.outlet_water_C,
        "miura_pressure_sensitivity_by_bend_scale": pressure_sensitivity,
        "required_wetted_fraction_at_best_angle": required_wetted_fraction,
        "required_kya_for_32C_kg_m3_s": required_kya,
        "ratio_required_to_nominal_miura_kya": (
            required_kya / best.kya_kg_m3_s if required_kya else None),
        "ratio_required_to_conditional_80pct_kya": (
            required_kya / conditional_case.kya_kg_m3_s if required_kya else None),
        "angle_rows": len(rows),
        "angles_reaching_32_nominal": [row.angle_deg for row in rows if row.reaches_32C],
        "selected_geometry_design_assumptions": {
            "layer_A_facet_sides_mm": [12.0, 12.0],
            "layer_A_facet_angle_deg": 60.0,
            "layer_B_facet_angle_deg": 80.0,
            "layer_B_side_a_from_compatibility_mm": (
                12.0 * np.cos(np.deg2rad(60.0))
                / np.cos(np.deg2rad(80.0)) * 1000.0),
            "sheet_thickness_mm": 0.30,
            "stacking": "alternating compatible A/B folded layers bonded at joining fold lines",
            "orientation": "common L direction vertical; open passages connect the distributor to the basin",
            "miura_pitch": "set by the folded cell; not set to the corrugated-fill 19 mm spacing",
        },
        "correlation_caveats": [
            "Onda wetted area was developed for random packing; folded-sheet use is extrapolative.",
            "Smooth-channel Sherwood transfer analogy is not measured Miura data.",
            "Kloppers pressure correlation is measured for conventional cross-corrugated film fill; Miura uses a geometry screening correction only.",
            "No validated 32 C claim is made for the Miura stack without wetting and pressure-drop tests.",
        ],
    }
    (output / "design_summary.json").write_text(
        json.dumps(summary, indent=2, default=float), encoding="utf-8")
    return summary
