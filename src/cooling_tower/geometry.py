"""Ideal sheet geometry, open volume, and drainage-direction geometry.

The Miura option is the compatible, alternating A/B stack described by
Schenk and Guest.  Its packing density and area follow the folded-cell
volume, rather than a spacing borrowed from conventional corrugated fill.
"""
from dataclasses import dataclass
from math import cos, pi, sin, sqrt, tan

import numpy as np


@dataclass(frozen=True)
class FillGeometry:
    """Geometric inputs used by the heat/mass and airflow closures."""

    name: str
    specific_area_m2_m3: float
    solid_fraction: float
    void_fraction: float
    tortuosity: float
    repeat_length_m: float
    fold_angle_rad: float
    facet_angle_rad: float
    H_m: float = 0.0
    S_m: float = 0.0
    L_m: float = 0.0
    V_m: float = 0.0
    area_ratio: float = 1.0
    stack_fold_angle_rad: float = 0.0
    stack_facet_angle_rad: float = 0.0
    H_A_m: float = 0.0
    H_B_m: float = 0.0

    @property
    def dry_hydraulic_diameter_m(self) -> float:
        """Volume-to-wetted-perimeter equivalent diameter, dry."""
        return 4.0 * self.void_fraction / self.specific_area_m2_m3

    @property
    def water_gravity_component_m_s2(self) -> float:
        """Gravity projected along the ideal downhill facet path."""
        return 9.80665 / self.tortuosity


def miura_geometry(a_m: float, b_m: float, facet_angle_rad: float,
                   fold_angle_rad: float,
                   sheet_thickness_m: float = 0.00030,
                   stack_facet_angle_rad: float = 1.3962634015954636
                   ) -> FillGeometry:
    """Return the cell metrics for a compatible alternating A/B Miura stack.

    ``facet_angle_rad`` and ``fold_angle_rad`` define layer A.  Layer B uses
    the same ``b`` and the supplied facet angle.  The A/B compatibility
    equations determine ``a_B`` and ``theta_B`` so that the two layers share
    the same outer ``S``, ``V`` and ``L`` dimensions.  Relative density uses
    Schenk and Guest's stacked-cell relation; no 19 mm spacing is applied to
    this geometry.

    The stack is oriented with the common ``L`` direction vertical for
    drainage.  The A/B fold depths create open passages across the stack.
    This ideal geometric model does not resolve supports, seams, or film
    redistribution.
    """
    if min(a_m, b_m, sheet_thickness_m) <= 0:
        raise ValueError("Facet sizes and sheet thickness must be positive")
    gamma_a, theta_a = facet_angle_rad, fold_angle_rad
    gamma_b = stack_facet_angle_rad
    if not (0 < theta_a < pi / 2 and 0 < gamma_a < gamma_b < pi / 2):
        raise ValueError("Require 0 < theta_A < 90 and 0 < gamma_A < gamma_B < 90 degrees")

    # Equations (11)-(13) of Schenk and Guest enforce a compatible A/B pair.
    a_b = a_m * cos(gamma_a) / cos(gamma_b)
    fold_cos_b = cos(theta_a) * tan(gamma_a) / tan(gamma_b)
    if not 0.0 < fold_cos_b < 1.0:
        raise ValueError("The selected A/B angles do not define a folded layer B")
    theta_b = float(np.arccos(fold_cos_b))

    def envelope(a: float, gamma: float, theta: float):
        H = a * sin(theta) * sin(gamma)
        S = (b_m * cos(theta) * tan(gamma)
             / sqrt(1.0 + (cos(theta) * tan(gamma)) ** 2))
        L = a * sqrt(1.0 - sin(theta) ** 2 * sin(gamma) ** 2)
        V = b_m / sqrt(1.0 + (cos(theta) * tan(gamma)) ** 2)
        return H, S, L, V

    h_a, s_a, l_a, v_a = envelope(a_m, gamma_a, theta_a)
    h_b, s_b, l_b, v_b = envelope(a_b, gamma_b, theta_b)
    if h_b <= h_a:
        raise ValueError("The stack relation requires H_B > H_A")
    if not all(np.isclose(x, y, rtol=1e-9, atol=1e-12)
               for x, y in ((s_a, s_b), (l_a, l_b), (v_a, v_b))):
        raise ValueError("The selected A/B layers failed the compatibility check")

    # Equation (19) gives the fraction of packed-cell volume occupied by PVC.
    density_ratio = (sheet_thickness_m / l_a) * (
        sqrt(1.0 + (l_a / h_a) ** 2 + (v_a / s_a) ** 2)
        / (h_b / h_a - 1.0)
        + sqrt(1.0 + (l_a / h_b) ** 2 + (v_b / s_b) ** 2)
        / (1.0 - h_a / h_b))
    if not 0.0 < density_ratio < 1.0:
        raise ValueError("The A/B stack has an invalid solid-volume fraction")

    # Two exposed faces per unit sheet area; density_ratio = t * A_one_face/V.
    specific_area = 2.0 * density_ratio / sheet_thickness_m
    path_a = sqrt(1.0 + (h_a / l_a) ** 2)
    path_b = sqrt(1.0 + (h_b / l_b) ** 2)
    path_factor = 0.5 * (path_a + path_b)
    return FillGeometry(
        "Miura A/B stack", specific_area, density_ratio,
        1.0 - density_ratio, path_factor, 2.0 * l_a,
        theta_a, gamma_a, 0.5 * (h_a + h_b), s_a, l_a, v_a,
        density_ratio, theta_b, gamma_b, h_a, h_b)


def sinusoidal_corrugated_geometry(pitch_m: float = 0.019,
                                   thickness_m: float = 0.00030,
                                   amplitude_m: float = 0.00475,
                                   wavelength_m: float = 0.038,
                                   points: int = 12001) -> FillGeometry:
    """Representative vertical sinusoid for the unspecified PVC reference.

    Amplitude is one quarter of the stated 19 mm sheet pitch and wavelength
    is two pitches. This is an explicit comparison geometry, not a recovered
    dimension from the problem statement.
    """
    if min(pitch_m, thickness_m, wavelength_m) <= 0 or amplitude_m < 0:
        raise ValueError("Invalid sinusoid dimensions")
    x = np.linspace(0.0, 2.0 * pi, points)
    slope = (2.0 * pi * amplitude_m / wavelength_m) * np.cos(x)
    area_ratio = float(np.trapezoid(np.sqrt(1.0 + slope * slope), x) / (2.0 * pi))
    specific_area = 2.0 * area_ratio / pitch_m
    solid = thickness_m * area_ratio / pitch_m
    return FillGeometry("Corrugated PVC", specific_area, solid, 1.0-solid,
                        1.0, wavelength_m, 0.0, 0.0,
                        area_ratio=area_ratio)
