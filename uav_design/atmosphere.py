"""Air properties at the flying field.

Pressure from the ISA (standard) troposphere at the field elevation, density
from the ideal-gas law at the *actual* temperature, viscosity from Sutherland.
A hot, 540 m high field has ~11 % less density than sea level, which raises
every flight speed by ~6 % - worth knowing before the first launch.
"""
import math

R_AIR = 287.05  # J/(kg K)


def air_properties(elevation_m: float, temperature_C: float) -> dict:
    T = temperature_C + 273.15
    p = 101325.0 * (1.0 - 2.25577e-5 * elevation_m) ** 5.25588   # ISA pressure
    rho = p / (R_AIR * T)                                          # ideal gas
    mu = 1.458e-6 * T ** 1.5 / (T + 110.4)                         # Sutherland
    return {"T_K": T, "p_Pa": p, "rho": rho, "mu": mu, "nu": mu / rho,
            "rho_sea_level_ISA": 1.225}


def reynolds(rho: float, V: float, chord: float, mu: float) -> float:
    """Re = rho V c / mu   (Lecture 13, eq. 19)."""
    return rho * V * chord / mu
