#!/usr/bin/env python3
"""
Independent reference values for the liquid lithium transport property materials
(TritiumDiffusivityLithium and TritiumSolubilityLithium).

Each correlation is evaluated here in the form and units in which it is published, and converted
to SI (diffusivity in m^2/s, solubility in atoms m^-3 Pa^-1/2) at the end, so that this script does
not reuse the converted coefficients of LithiumPropertyHelper.h. It writes the gold CSV files of the
CSVDiff tests in this directory.

Unit system: temperature in K, pressure in Pa unless a published form states otherwise.
"""

import math
import os
import sys

# Physical constants, same values as TMAP8PhysicalConstants (CODATA 2018 / NIST)
R = 8.31446261815324  # J/mol/K
N_A = 6.02214076e23  # 1/mol
ATM = 101325.0  # Pa/atm
TORR = ATM / 760.0  # Pa/torr
CAL = 4.184  # J/cal
M_LI = 6.941  # g/mol, natural lithium


def density(T):
    """Liquid Li density (kg/m^3), APEX database (Sze et al., 1999) from Ohse (1985)."""
    return 278.5 - 0.04657 * T + 274.6 * (1.0 - T / 3500.0) ** 0.467


def atom_density(T, molar_mass=M_LI):
    """Li atom density (atoms/m^3)."""
    return density(T) * 1000.0 * N_A / molar_mass


# Diffusivity correlations, published forms, returned in m^2/s
def d_alire1976(T):
    # D (cm^2/s) = 13 exp(-2.5e4 cal/mol / (R T))
    return 13.0 * math.exp(-2.5e4 * CAL / (R * T)) * 1e-4


def d_moriyama1992(T):
    # log10 D (cm^2/s) = -8.562 + 1.737 log10 T - 110 / T
    return 10.0 ** (-8.562 + 1.737 * math.log10(T) - 110.0 / T) * 1e-4


def d_fukada2005(T):
    # D (m^2/s) = 1.38 exp(-162 kJ/mol / (R T))
    return 1.38 * math.exp(-162.0e3 / (R * T))


# Solubility correlations: return the atom ratio x (H/Li) per sqrt(Pa), then multiply by N_Li
def x_veleckis1974(T):
    # ln K' (atm^-1/2) = -6.498 + 6182 / T, K' = x / sqrt(P_atm)
    return math.exp(-6.498 + 6182.0 / T) / math.sqrt(ATM)


def x_katsuta1977(T):
    # log10 K_T (Pa^1/2 / (H/Li)) = 4.92 - 2320 / T, K_T = sqrt(P) / x
    return 1.0 / 10.0 ** (4.92 - 2320.0 / T)


def x_smith1979(A, B):
    # ln K_s (torr^1/2 / mole fraction) = A - B / T, K_s = sqrt(P_torr) / x
    return lambda T: 1.0 / (math.exp(A - B / T) * math.sqrt(TORR))


def x_fukada2005(T):
    # corrected Eq. (11): K = 4.80e-6 exp(+51.4 kJ/mol / (R T)) (H/Li) Pa^-1/2
    return 4.80e-6 * math.exp(51.4e3 / (R * T))


def x_fukada2005_refit(T):
    # TMAP8 refit of Fig. 5: K = 9.175e-6 exp(+47.3 kJ/mol / (R T)) (H/Li) Pa^-1/2
    return 9.175e-6 * math.exp(47.3e3 / (R * T))


def solubility(x_of_T, molar_mass=M_LI):
    return lambda T: atom_density(T, molar_mass) * x_of_T(T)


DIFFUSIVITY = {
    "Alire1976": d_alire1976,
    "Moriyama1992": d_moriyama1992,
    "Fukada2005": d_fukada2005,
}
SOLUBILITY = {
    "Veleckis1974": solubility(x_veleckis1974),
    "Katsuta1977": solubility(x_katsuta1977),
    "Smith1979Hydrogen": solubility(x_smith1979(9.842, 6242.0)),
    "Smith1979Deuterium": solubility(x_smith1979(9.515, 5644.0)),
    "Smith1979Tritium": solubility(x_smith1979(9.226, 5085.0)),
    "Fukada2005": solubility(x_fukada2005),
    "Fukada2005Refit": solubility(x_fukada2005_refit),
}

# Three in-range temperatures per model (K): lower bound, interior, upper bound
DIFFUSIVITY_TEMPERATURES = {
    "Alire1976": (898.15, 1040.0, 1178.15),
    "Moriyama1992": (640.0, 820.0, 1000.0),
    "Fukada2005": (773.15, 850.0, 923.15),
}
SOLUBILITY_TEMPERATURES = {
    "Veleckis1974": (983.15, 1080.0, 1176.15),
    "Katsuta1977": (741.15, 825.0, 909.15),
    "Smith1979Hydrogen": (973.15, 1123.15, 1273.15),
    "Smith1979Deuterium": (973.15, 1123.15, 1273.15),
    "Smith1979Tritium": (973.15, 1123.15, 1273.15),
    "Fukada2005": (773.15, 850.0, 923.15),
    "Fukada2005Refit": (773.15, 850.0, 923.15),
}

# Single-point reference values: name -> (value, temperature)
SINGLE_POINTS = {
    # Moriyama1992 measured for T, scaled to H: sqrt(3/1)
    "lithium_diffusivity_isotope_scaling": (
        math.sqrt(3.0) * d_moriyama1992(800.0),
        800.0,
    ),
    # Alire1976 with prefactor_scaling = 2 and activation_energy_scaling = 1.1
    "lithium_diffusivity_scaled_reference_point": (
        2.0 * 13.0e-4 * math.exp(-1.1 * 2.5e4 * CAL / (R * 1000.0)),
        1000.0,
    ),
    # Smith1979Tritium with prefactor_scaling = 0.5 and activation_energy_scaling = 0.9; the
    # activation energy of the published fit is -5085 R
    "lithium_solubility_scaled_reference_point": (
        0.5
        * atom_density(1100.0)
        * math.exp(-9.226)
        / math.sqrt(TORR)
        * math.exp(0.9 * 5085.0 / 1100.0),
        1100.0,
    ),
    # Smith1979Hydrogen for 6Li-enriched (95 at.%) lithium, M = 0.95 * 6.015 + 0.05 * 7.016
    "lithium_solubility_enriched_molar_mass": (
        solubility(x_smith1979(9.842, 6242.0), 0.95 * 6.015 + 0.05 * 7.016)(1000.0),
        1000.0,
    ),
}


def write_csv(path, header, row):
    with open(path, "w") as f:
        f.write(",".join(header) + "\n")
        f.write(",".join("%.12g" % v for v in row) + "\n")


def main(out_dir):
    os.makedirs(out_dir, exist_ok=True)
    header3 = [
        "time",
        "ad_value_1",
        "ad_value_2",
        "ad_value_3",
        "value_1",
        "value_2",
        "value_3",
    ]
    for kind, models, temps in (
        ("diffusivity", DIFFUSIVITY, DIFFUSIVITY_TEMPERATURES),
        ("solubility", SOLUBILITY, SOLUBILITY_TEMPERATURES),
    ):
        for name, f in models.items():
            values = [f(T) for T in temps[name]]
            write_csv(
                os.path.join(out_dir, "lithium_%s_%s_out.csv" % (kind, name.lower())),
                header3,
                [0.0] + values + values,
            )
    for name, (value, _) in SINGLE_POINTS.items():
        write_csv(
            os.path.join(out_dir, name + "_out.csv"),
            ["time", "ad_value", "value"],
            [0.0, value, value],
        )


def check(gold_dir):
    """Regenerate the gold files in a temporary directory and compare them with gold_dir."""
    import filecmp
    import tempfile

    with tempfile.TemporaryDirectory() as tmp:
        main(tmp)
        stale = [
            name
            for name in sorted(os.listdir(tmp))
            if not filecmp.cmp(
                os.path.join(tmp, name), os.path.join(gold_dir, name), shallow=False
            )
        ]
    if stale:
        print("Gold files differ from the reference values: " + ", ".join(stale))
        return 1
    print("All gold files match the reference values.")
    return 0


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--check":
        sys.exit(check(sys.argv[2] if len(sys.argv) > 2 else "gold"))
    main(sys.argv[1] if len(sys.argv) > 1 else "gold")
