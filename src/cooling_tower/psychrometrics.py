"""Psychrometric state and enthalpy calculations.

PsychroLib supplies saturation humidity and the inlet humidity from the
specified dry-bulb/wet-bulb pair. The small enthalpy functions below are
kept here so their reference state and units are visible to the reader.
"""
from dataclasses import dataclass
from math import isfinite

from scipy.optimize import brentq
import psychrolib

from .constants import CP_DRY_AIR, CP_VAPOUR, CP_WATER, H_VAPOUR_0

psychrolib.SetUnitSystem(psychrolib.SI)


def saturation_humidity_ratio(temperature_C: float, pressure_Pa: float) -> float:
    """Return kg water vapour per kg dry air at saturation."""
    return float(psychrolib.GetSatHumRatio(float(temperature_C), float(pressure_Pa)))


def inlet_humidity_ratio(dry_bulb_C: float, wet_bulb_C: float,
                         pressure_Pa: float) -> float:
    """Convert the inlet dry-/wet-bulb pair to a humidity ratio."""
    return float(psychrolib.GetHumRatioFromTWetBulb(
        float(dry_bulb_C), float(wet_bulb_C), float(pressure_Pa)))


def liquid_enthalpy(temperature_C: float) -> float:
    """Liquid-water enthalpy, J/kg water, with h_l(0 °C)=0."""
    return CP_WATER * temperature_C


def vapour_enthalpy(temperature_C: float) -> float:
    """Water-vapour enthalpy, J/kg water, with h_v(0 °C)=2.501 MJ/kg."""
    return H_VAPOUR_0 + CP_VAPOUR * temperature_C


@dataclass(frozen=True)
class GasState:
    """Equilibrium gas state, including suspended liquid mist if present."""

    temperature_C: float
    total_humidity: float
    vapour_humidity: float
    mist_humidity: float
    enthalpy_J_kg_dry_air: float
    heat_capacity_J_kg_dry_air_K: float
    branch: str


def gas_enthalpy(temperature_C: float, total_humidity: float,
                 pressure_Pa: float) -> float:
    """Mixture enthalpy per kg dry air for unsaturated or misty air."""
    y_sat = saturation_humidity_ratio(temperature_C, pressure_Pa)
    y_vapour = min(total_humidity, y_sat)
    y_mist = max(0.0, total_humidity - y_vapour)
    return (CP_DRY_AIR * temperature_C
            + y_vapour * vapour_enthalpy(temperature_C)
            + y_mist * liquid_enthalpy(temperature_C))


def recover_gas_state(enthalpy_J_kg_dry_air: float, total_humidity: float,
                      pressure_Pa: float) -> GasState:
    """Recover gas temperature and select the correct saturation branch.

    In unsaturated air, all water in the bulk gas is vapour. In the
    supersaturated branch, vapour is at saturation and excess total water
    is carried as suspended liquid mist. Total water and total enthalpy are
    conserved by the tower balances.
    """
    h = float(enthalpy_J_kg_dry_air)
    y = float(total_humidity)
    if y < 0 or not isfinite(h + y):
        raise ValueError("Gas enthalpy and total humidity must be finite, with Y >= 0")

    # Invert the unsaturated enthalpy relation analytically first.
    t_unsat = (h - H_VAPOUR_0 * y) / (CP_DRY_AIR + CP_VAPOUR * y)
    if y <= saturation_humidity_ratio(t_unsat, pressure_Pa):
        y_vapour, y_mist, branch = y, 0.0, "unsaturated"
        t_gas = t_unsat
    else:
        def residual(t: float) -> float:
            return gas_enthalpy(t, y, pressure_Pa) - h

        t_gas = brentq(residual, -80.0, 150.0, xtol=1e-10)
        y_vapour = saturation_humidity_ratio(t_gas, pressure_Pa)
        y_mist = max(0.0, y - y_vapour)
        branch = "saturated_with_mist"

    cp_gas = (CP_DRY_AIR + y_vapour * CP_VAPOUR + y_mist * CP_WATER)
    return GasState(t_gas, y, y_vapour, y_mist, h, cp_gas, branch)
