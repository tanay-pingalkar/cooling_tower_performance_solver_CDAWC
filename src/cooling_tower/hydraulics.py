"""Wet-fill pressure loss estimates and their limits.

The empirical anchor is the cross-corrugated film-fill test correlation of
Kloppers & Kröger (2003). Miura sheets have not been tested by that paper;
the geometry correction below is consequently a screening analogy, never a
validated Miura pressure-drop correlation.
"""
from dataclasses import dataclass
from math import atan, sin

import psychrolib

from .constants import GRAVITY, OperatingPoint
from .geometry import FillGeometry
from .thermal import ThermalResult
from .transfer import TransferClosure


@dataclass(frozen=True)
class PressureResult:
    """Pressure-loss components in Pa and coefficient in 1/m."""

    empirical_kfdm1_per_m: float
    geometry_delta_k: float
    effective_kfdm1_per_m: float
    friction_drag_loss_Pa: float
    momentum_correction_Pa: float
    buoyancy_correction_Pa: float
    fill_pressure_drop_Pa: float
    total_pressure_drop_Pa: float
    fan_power_kW: float
    mean_air_density_kg_m3: float
    mean_passage_velocity_m_s: float


def kloppers_film_kfdm1(water_flux_kg_m2_s: float,
                        dry_air_flux_kg_m2_s: float) -> float:
    """Return Eq. (11) Table 3 K_fdm1 [m^-1] for tested film fill.

    The original units are kg/(m² s) for both superficial mass fluxes.
    Its tested cross-corrugated fill was a 1.2 m stack of four 0.3 m layers.
    """
    Gw, Ga = water_flux_kg_m2_s, dry_air_flux_kg_m2_s
    if Gw <= 0 or Ga <= 0:
        raise ValueError("Kloppers correlation requires positive mass fluxes")
    return (3.897830 * Gw**0.777271 * Ga**-2.114727
            + 15.327472 * Gw**0.215975 * Ga**0.079696)


def _geometry_friction_per_m(transfer: TransferClosure,
                             geometry: FillGeometry) -> float:
    """Darcy friction coefficient per height on frontal-area velocity basis.

    The duct relation uses the velocity inside the open passage. Kloppers'
    fill coefficient uses frontal/superficial velocity, so the conversion
    contributes a factor 1/epsilon_g^2.
    """
    return (transfer.darcy_friction_factor * geometry.tortuosity
            / max(transfer.wet_hydraulic_diameter_m, 1e-12)
            / max(transfer.gas_void_fraction, 1e-6) ** 2)


def pressure_drop(geometry: FillGeometry, operating: OperatingPoint,
                  transfer: TransferClosure, thermal: ThermalResult,
                  reference_geometry: FillGeometry,
                  reference_transfer: TransferClosure,
                  bend_loss_scale: float = 0.5) -> PressureResult:
    """Estimate wet-fill Δp using Kloppers plus a stated geometry sensitivity.

    The conventional film-fill correlation supplies the base K_fd,m1. The
    smooth-channel friction difference between Miura and reference geometry
    supplies a first-order correction. A Miura cell also creates turning and
    separation losses. Since no Miura wet-loss test data exist, that uncertain
    contribution is bracketed as ``bend_loss_scale`` times a repeated-turn
    minor-loss estimate (0 to 1 in the design sweep).
    """
    if not 0.0 <= bend_loss_scale <= 1.0:
        raise ValueError("bend_loss_scale must be between zero and one")
    Z = operating.fill_height_m
    empirical = kloppers_film_kfdm1(
        operating.water_flux_kg_m2_s, operating.dry_air_flux_kg_m2_s)

    # Difference of idealized wet smooth-duct friction per unit height. This
    # keeps the measured film-fill correlation as the anchor rather than
    # pretending that a smooth-channel formula alone captures fill drag.
    correction = (_geometry_friction_per_m(transfer, geometry)
                  - _geometry_friction_per_m(reference_transfer,
                                             reference_geometry))

    if geometry.name.startswith("Miura"):
        beta = atan(geometry.H_m / geometry.L_m)
        n_turns = Z / max(geometry.repeat_length_m, 1e-9)
        # A downhill path alternates between +beta and -beta, giving a
        # direction change of 2 beta at each idealized repeat. This elementary
        # bend loss is a sensitivity term, not a Miura-fill fitted result.
        turn_k_per_m = (n_turns * 2.0 * sin(beta) ** 2 / Z
                        / max(transfer.gas_void_fraction, 1e-6) ** 2)
        correction += bend_loss_scale * turn_k_per_m

    effective = max(0.05 * empirical, empirical + correction)

    p = operating.pressure_Pa
    psychrolib.SetUnitSystem(psychrolib.SI)
    y_in = psychrolib.GetHumRatioFromTWetBulb(
        operating.air_dry_bulb_C, operating.air_wet_bulb_C, p)
    rho_in = psychrolib.GetMoistAirDensity(
        operating.air_dry_bulb_C, y_in, p)
    y_out = thermal.outlet_air_humidity
    rho_out = psychrolib.GetMoistAirDensity(thermal.outlet_air_C, y_out, p)
    rho_mean = 2.0 / (1.0 / rho_in + 1.0 / rho_out)
    moist_flux_in = operating.dry_air_flux_kg_m2_s * (1.0 + y_in)
    moist_flux_out = operating.dry_air_flux_kg_m2_s * (1.0 + y_out)
    moist_flux_mean = 0.5 * (moist_flux_in + moist_flux_out)
    v_in = moist_flux_in / rho_in
    v_out = moist_flux_out / rho_out
    v_mean = moist_flux_mean / rho_mean

    # K_fd,m1*Z is referenced to mean moist-air velocity, consistent with
    # Kloppers & Kröger's Eq. (9). Eq. (7) adds momentum and buoyancy terms.
    dp_fd = effective * Z * 0.5 * rho_mean * v_mean**2
    dp_momentum = rho_out * v_out**2 - rho_in * v_in**2
    dp_buoyancy = -(rho_in - rho_mean) * GRAVITY * Z
    dp_fill = dp_fd + dp_momentum + dp_buoyancy
    if dp_fill <= 0:
        raise RuntimeError("Calculated fill pressure loss is non-positive")

    # Fan volume is calculated at the predicted outlet air state. Mist mass is
    # excluded from the gas volume; this is an explicit non-entrainment model.
    outlet_volume_m3_s = (operating.dry_air_flux_kg_m2_s
                          * operating.plan_area_m2
                          * psychrolib.GetMoistAirVolume(
                              thermal.outlet_air_C,
                              thermal.outlet_air_humidity, p))
    total_dp = dp_fill + operating.other_pressure_loss_Pa
    fan_kW = (outlet_volume_m3_s * total_dp
              / operating.fan_efficiency / 1000.0)
    return PressureResult(
        empirical, correction, effective, dp_fd, dp_momentum, dp_buoyancy,
        dp_fill, total_dp, fan_kW, rho_mean, v_mean)
