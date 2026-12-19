"""Steady counterflow CDAWC heat/mass balances solved as a BVP.

The integration coordinate is physical fill height z (bottom to top). The
four states are total water in the gas, gas enthalpy, downward liquid flow
magnitude, and liquid temperature. Their boundary values are split between
the bottom air inlet and the top water inlet, so ``solve_bvp`` is the natural
SciPy solver here; it avoids shooting from an unknown cold-water temperature.
"""
from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_bvp

from .constants import (CP_WATER, OperatingPoint)
from .psychrometrics import (gas_enthalpy, inlet_humidity_ratio,
                             liquid_enthalpy, recover_gas_state,
                             saturation_humidity_ratio, vapour_enthalpy)


@dataclass(frozen=True)
class ThermalResult:
    """Thermal solution and balance diagnostics in SI units."""

    z_m: np.ndarray
    total_humidity: np.ndarray
    gas_enthalpy_J_kg_da: np.ndarray
    liquid_flux_kg_m2_s: np.ndarray
    liquid_temperature_C: np.ndarray
    gas_temperature_C: np.ndarray
    gas_vapour_humidity: np.ndarray
    gas_mist_humidity: np.ndarray
    gas_branch: tuple[str, ...]
    outlet_water_C: float
    outlet_air_C: float
    outlet_air_humidity: float
    outlet_mist_humidity: float
    evaporated_water_kg_m2_s: float
    mass_balance_residual_kg_m2_s: float
    energy_balance_residual_W_m2: float
    solver_nodes: int
    solver_iterations: int


def _bounded_trial_gas_state(enthalpy: float, humidity: float,
                             pressure: float):
    """Keep Newton's temporary BVP guesses inside psychrometric limits.

    ``solve_bvp`` probes trial states that are not physical while building
    its Jacobian. The accepted solution is always recovered from the original
    unmodified states below. Clipping only this RHS evaluation prevents an
    irrelevant Newton iterate above PsychroLib's temperature range from
    aborting the whole solve.
    """
    y_trial = float(np.clip(humidity, 0.0, 0.10))
    h_low = gas_enthalpy(-80.0, y_trial, pressure)
    h_high = gas_enthalpy(80.0, y_trial, pressure)
    h_trial = float(np.clip(enthalpy, h_low, h_high))
    return recover_gas_state(h_trial, y_trial, pressure)


def solve_cda(operating: OperatingPoint, kya_kg_m3_s: float,
              lewis_number: float = 1.0, samples: int = 101,
              tolerance: float = 2.0e-5) -> ThermalResult:
    """Solve the height-coordinate CDAWC equations for the SY tower.

    Positive ``J`` denotes water evaporating from the liquid to the gas;
    positive ``q`` denotes sensible heat passing from water to gas. The
    interfacial humidity is saturated at the local liquid temperature.
    Lewis number one closes heat transfer from mass transfer using the
    moist-gas heat capacity. PsychroLib selects the unsaturated or
    saturated-with-mist bulk-gas branch at every height.
    """
    if kya_kg_m3_s <= 0 or lewis_number <= 0 or samples < 8:
        raise ValueError("kYa and Lewis number must be positive; use >=8 samples")

    G = operating.dry_air_flux_kg_m2_s
    L_in = operating.water_flux_kg_m2_s
    Z = operating.fill_height_m
    p = operating.pressure_Pa
    yin = inlet_humidity_ratio(
        operating.air_dry_bulb_C, operating.air_wet_bulb_C, p)
    hin = gas_enthalpy(operating.air_dry_bulb_C, yin, p)

    # State vector: [Y_total, H_g, L, T_L]. H_g is J/kg dry air;
    # L is the downward liquid flux magnitude in kg/(m2 s).
    def rhs(z: np.ndarray, state: np.ndarray) -> np.ndarray:
        derivative = np.zeros_like(state)
        for i in range(z.size):
            y_total, h_g, liquid_flux, t_liquid = state[:, i]
            gas = _bounded_trial_gas_state(h_g, y_total, p)
            t_liquid = float(np.clip(t_liquid, -30.0, 120.0))
            driving_humidity = (saturation_humidity_ratio(t_liquid, p)
                                - gas.vapour_humidity)
            # A tiny negative driving force can arise from BVP trial states;
            # retain its sign so the differential equations remain smooth.
            J = kya_kg_m3_s * driving_humidity
            q = (kya_kg_m3_s * lewis_number
                 * gas.heat_capacity_J_kg_dry_air_K
                 * (t_liquid - gas.temperature_C))
            derivative[0, i] = J / G
            h_v_interface = vapour_enthalpy(t_liquid)
            derivative[1, i] = (J * h_v_interface + q) / G
            derivative[2, i] = J
            derivative[3, i] = (
                q + J * (h_v_interface - liquid_enthalpy(t_liquid))
            ) / (max(liquid_flux, 0.05 * L_in) * CP_WATER)
        return derivative

    def boundary(bottom: np.ndarray, top: np.ndarray) -> np.ndarray:
        # z=0: known entering air. z=Z: known entering hot water.
        return np.array([
            bottom[0] - yin,
            bottom[1] - hin,
            top[2] - L_in,
            top[3] - operating.hot_water_C,
        ])

    z = np.linspace(0.0, Z, samples)
    fraction = z / Z
    initial = np.vstack([
        yin + 0.003 * fraction,
        hin + 45_000.0 * fraction,
        L_in - 0.003 * (1.0 - fraction),
        operating.air_wet_bulb_C + 2.0 + 6.0 * fraction,
    ])
    solution = solve_bvp(rhs, boundary, z, initial,
                         tol=tolerance, max_nodes=4000, verbose=0)
    if not solution.success:
        raise RuntimeError(f"CDAWC solve_bvp failed: {solution.message}")

    z_out = np.linspace(0.0, Z, samples)
    y, h, liquid, t_liquid = solution.sol(z_out)
    gases = [recover_gas_state(float(h[i]), float(y[i]), p)
             for i in range(z_out.size)]
    t_gas = np.array([g.temperature_C for g in gases])
    y_vapour = np.array([g.vapour_humidity for g in gases])
    y_mist = np.array([g.mist_humidity for g in gases])
    branches = tuple(g.branch for g in gases)

    # Exact integrated checks implied by the local balances. The tolerances
    # are relative to the total transported mass and heat, not zero scales.
    evaporation = G * (y[-1] - yin)
    mass_residual = evaporation - (L_in - liquid[0])
    gas_energy_rise = G * (h[-1] - hin)
    water_energy_drop = (L_in * liquid_enthalpy(operating.hot_water_C)
                         - liquid[0] * liquid_enthalpy(t_liquid[0]))
    energy_residual = gas_energy_rise - water_energy_drop
    return ThermalResult(
        z_out, y, h, liquid, t_liquid, t_gas, y_vapour, y_mist,
        branches, float(t_liquid[0]), float(t_gas[-1]), float(y_vapour[-1]),
        float(y_mist[-1]), float(evaporation), float(mass_residual),
        float(energy_residual), solution.x.size, solution.niter)
