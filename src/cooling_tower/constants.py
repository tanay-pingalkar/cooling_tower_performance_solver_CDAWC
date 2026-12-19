"""Shared physical constants and the SY operating point.

All solver quantities use SI units. Temperatures passed to PsychroLib and
the energy equations are degrees Celsius. Specific enthalpy uses a 0 °C
liquid-water reference.
"""
from dataclasses import dataclass


CP_WATER = 4180.0       # J/(kg K), liquid water
CP_DRY_AIR = 1006.0     # J/(kg dry air K)
CP_VAPOUR = 1860.0      # J/(kg water vapour K)
H_VAPOUR_0 = 2.501e6    # J/kg water, at 0 °C reference
GRAVITY = 9.80665       # m/s²


@dataclass(frozen=True)
class OperatingPoint:
    """Given problem conditions and explicit comparison assumptions."""

    water_flow_m3_h: float = 500.0
    water_density_kg_m3: float = 1000.0
    hot_water_C: float = 40.0
    target_water_C: float = 32.0
    air_dry_bulb_C: float = 33.0
    air_wet_bulb_C: float = 27.0
    pressure_Pa: float = 101300.0
    dry_air_flux_kg_m2_s: float = 2.75
    fill_height_m: float = 1.0
    plan_area_m2: float = 46.0
    sheet_pitch_m: float = 0.019
    sheet_thickness_m: float = 0.00030
    pvc_density_kg_m3: float = 1380.0
    fan_efficiency: float = 0.65
    other_pressure_loss_Pa: float = 50.0

    @property
    def water_mass_flow_kg_s(self) -> float:
        return self.water_flow_m3_h * self.water_density_kg_m3 / 3600.0

    @property
    def water_flux_kg_m2_s(self) -> float:
        return self.water_mass_flow_kg_s / self.plan_area_m2

    @property
    def target_duty_W(self) -> float:
        """Circulation-based sensible duty needed to cool 40 °C to 32 °C."""
        return (self.water_mass_flow_kg_s * CP_WATER
                * (self.hot_water_C - self.target_water_C))
