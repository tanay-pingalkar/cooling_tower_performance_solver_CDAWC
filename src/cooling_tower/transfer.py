"""Wetted-film estimate and gas-side heat/mass transfer closure."""
from dataclasses import dataclass
from math import log, sqrt

import psychrolib

from .constants import OperatingPoint
from .geometry import FillGeometry
from .psychrometrics import inlet_humidity_ratio
from .wetting import onda_wetted_fraction


@dataclass(frozen=True)
class TransferClosure:
    """Geometry-based coefficients passed to the CDAWC balance."""

    wetted_fraction: float
    wetted_area_m2_m3: float
    dry_hydraulic_diameter_m: float
    wet_hydraulic_diameter_m: float
    film_thickness_m: float
    liquid_holdup_fraction: float
    gas_void_fraction: float
    gas_reynolds: float
    gas_schmidt: float
    sherwood: float
    darcy_friction_factor: float
    kya_kg_m3_s: float
    air_density_kg_m3: float
    dry_air_density_kg_m3: float
    air_velocity_m_s: float


def gas_duct_factors(reynolds: float, schmidt: float) -> tuple[float, float]:
    """Return Darcy friction factor and Sherwood number for a smooth duct.

    Laminar values use fully developed flow with constant wall concentration.
    Turbulent values use the Gnielinski heat/mass-transfer analogy. A
    linear blend over Re=2300--3000 is included as a numerical transition
    rule. Miura channels are not circular ducts, so this is an analogy.
    """
    if reynolds <= 0 or schmidt <= 0:
        raise ValueError("Reynolds and Schmidt numbers must be positive")
    if reynolds <= 2300.0:
        return 64.0 / reynolds, 3.66
    rt = max(reynolds, 3000.0)
    f_turb = (0.79 * log(rt) - 1.64) ** -2
    sh_turb = ((f_turb / 8.0) * (rt - 1000.0) * schmidt
               / (1.0 + 12.7 * sqrt(f_turb / 8.0)
                  * (schmidt ** (2.0 / 3.0) - 1.0)))
    if reynolds < 3000.0:
        blend = (reynolds - 2300.0) / 700.0
        f_lam = 64.0 / reynolds
        return ((1.0 - blend) * f_lam + blend * f_turb,
                (1.0 - blend) * 3.66 + blend * sh_turb)
    return f_turb, sh_turb


def estimate_transfer(geometry: FillGeometry, operating: OperatingPoint,
                      wetted_fraction_override: float | None = None,
                      enhancement: float = 1.0) -> TransferClosure:
    """Estimate wet film blockage and volumetric transfer coefficient.

    The water-film thickness comes from the gravity-film momentum balance.
    Gravity is projected onto the measured downhill Miura path through the
    geometry's tortuosity. The duct analogy then estimates gas-side transfer.
    The optional override is used only to answer "what wetting would be
    needed?" and does not claim that the value has been measured.
    """
    if enhancement <= 0:
        raise ValueError("Transfer enhancement must be positive")
    rho_l, mu_l, sigma = 994.0, 0.00072, 0.070
    a_s = geometry.specific_area_m2_m3
    f_w = (onda_wetted_fraction(operating.water_flux_kg_m2_s, a_s)
           if wetted_fraction_override is None else wetted_fraction_override)
    if not 0 < f_w <= 1:
        raise ValueError("Wetted fraction must lie in (0, 1]")
    a_w = f_w * a_s

    # Nusselt's laminar gravity-film result, Gamma = rho^2*g*delta^3/(3*mu).
    liquid_flow_per_wetted_width = operating.water_flux_kg_m2_s / a_w
    gravity_along_sheet = 9.80665 / geometry.tortuosity
    film = (3.0 * mu_l * liquid_flow_per_wetted_width
            / (rho_l * rho_l * gravity_along_sheet)) ** (1.0 / 3.0)
    liquid_holdup = a_w * film
    gas_void = geometry.void_fraction - liquid_holdup
    if gas_void <= 0:
        raise ValueError("The estimated water film closes the gas passages")
    dh_wet = 4.0 * gas_void / a_s

    pressure = operating.pressure_Pa
    inlet_y = inlet_humidity_ratio(
        operating.air_dry_bulb_C, operating.air_wet_bulb_C, pressure)
    # A 35 °C representative property state is used for the hydraulic closure.
    rho_g = float(psychrolib.GetMoistAirDensity(35.0, inlet_y, pressure))
    rho_da = rho_g / (1.0 + inlet_y)
    mu_g, diffusivity = 1.88e-5, 2.65e-5
    moist_air_flux = operating.dry_air_flux_kg_m2_s * (1.0 + inlet_y)
    velocity = moist_air_flux / (rho_g * gas_void)
    reynolds = rho_g * velocity * dh_wet / mu_g
    schmidt = mu_g / (rho_g * diffusivity)
    friction, sherwood = gas_duct_factors(reynolds, schmidt)
    k_c = sherwood * diffusivity / dh_wet
    kya = enhancement * rho_da * k_c * a_w

    return TransferClosure(
        f_w, a_w, geometry.dry_hydraulic_diameter_m, dh_wet, film,
        liquid_holdup, gas_void, reynolds, schmidt, sherwood, friction,
        kya, rho_g, rho_da, velocity)
