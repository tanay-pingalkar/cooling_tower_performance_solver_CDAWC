"""Onda wetted-area estimate, with its packing extrapolation kept explicit."""
from math import exp


def onda_wetted_fraction(water_flux_kg_m2_s: float,
                         area_m2_m3: float,
                         water_density_kg_m3: float = 994.0,
                         viscosity_Pa_s: float = 0.00072,
                         surface_tension_N_m: float = 0.070,
                         critical_surface_tension_N_m: float = 0.040) -> float:
    """Estimate the wetted fraction using Onda et al.'s random-packing fit.

    The fit uses a specific-area length scale and liquid Reynolds, Froude
    and Weber groups. PVC's critical surface tension is set to 0.040 N/m.
    Onda's original data concern conventional random packings, so applying
    this equation to folded sheets is a screening assumption.
    """
    if min(water_flux_kg_m2_s, area_m2_m3, water_density_kg_m3,
           viscosity_Pa_s, surface_tension_N_m) <= 0:
        raise ValueError("Wetting-correlation inputs must be positive")
    L = water_flux_kg_m2_s
    ap = area_m2_m3
    rho, mu, sigma = water_density_kg_m3, viscosity_Pa_s, surface_tension_N_m
    reynolds = L / (ap * mu)
    froude = L * L * ap / (rho * rho * 9.80665)
    weber = L * L / (rho * sigma * ap)
    exponent = (-1.45 * (critical_surface_tension_N_m / sigma) ** 0.75
                * reynolds ** 0.10 * froude ** -0.05 * weber ** 0.20)
    return min(1.0, max(0.0, 1.0 - exp(exponent)))
