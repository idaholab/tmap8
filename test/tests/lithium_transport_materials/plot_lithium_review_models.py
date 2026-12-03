#!/usr/bin/env python3

"""
Plot the liquid lithium hydrogen isotope diffusivity and solubility correlations implemented in
TMAP8 (TritiumDiffusivityLithium and TritiumSolubilityLithium).

Intended use: regenerate the two documentation figures that are included with `!media` in
TritiumDiffusivityLithium.md and TritiumSolubilityLithium.md. The script is a test of
test/tests/lithium_transport_materials, linked from doc/content/source/materials/figures. Run it
from any directory:

    python plot_lithium_review_models.py

Outputs (written next to the path the script is run through):
    lithium_diffusivity_models.png  -- D (m^2/s) versus 1000/T, one curve per model, with the
                                       published data of Moriyama et al. (1992), Table 1
    lithium_solubility_models.png   -- K_s (atoms m^-3 Pa^-1/2) versus 1000/T, one curve per
                                       model, with the data of Fukada et al. (2005), Fig. 5

Each curve is drawn over the documented temperature range of its model. The correlations are
evaluated in their published forms by lithium_reference_values.py, which also generates the gold
files of the CSVDiff tests of this directory, so that the figures show the values that the tests
verify against the C++ implementation.
"""

import importlib.util
import os
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# The figures are written next to the path the script is run from (the symbolic link in
# doc/content/source/materials/figures when MooseDocs runs it). The reference values are found from
# the real location of the script.
FIG_DIR = Path(os.path.abspath(__file__)).parent
SCRIPT_DIR = Path(__file__).resolve().parent

_spec = importlib.util.spec_from_file_location(
    "lithium_reference_values", SCRIPT_DIR / "lithium_reference_values.py"
)
ref = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ref)

# Documented temperature ranges (K) of the models, as in LithiumPropertyHelper.h
DIFFUSIVITY_RANGES = {
    "Alire1976": (898.15, 1178.15),
    "Moriyama1992": (640.0, 1000.0),
    "Fukada2005": (773.15, 923.15),
}
SOLUBILITY_RANGES = {
    "Veleckis1974": (983.15, 1176.15),
    "Katsuta1977": (741.15, 909.15),
    "Smith1979Hydrogen": (973.15, 1273.15),
    "Smith1979Deuterium": (973.15, 1273.15),
    "Smith1979Tritium": (973.15, 1273.15),
    "Fukada2005": (773.15, 923.15),
    "Fukada2005Refit": (773.15, 923.15),
}
DIFFUSIVITY_LABELS = {
    "Alire1976": "Alire1976, hydrogen",
    "Moriyama1992": "Moriyama1992, tritium",
    "Fukada2005": "Fukada2005, hydrogen",
}
SOLUBILITY_LABELS = {
    "Veleckis1974": "Veleckis1974, hydrogen",
    "Katsuta1977": "Katsuta1977, hydrogen",
    "Smith1979Hydrogen": "Smith1979Hydrogen",
    "Smith1979Deuterium": "Smith1979Deuterium",
    "Smith1979Tritium": "Smith1979Tritium",
    "Fukada2005": "Fukada2005, hydrogen (corrected Eq. 11)",
    "Fukada2005Refit": "Fukada2005Refit, hydrogen (refit of Fig. 5)",
}

# Moriyama et al. (1992), Table 1, 0.5 mm capillary: temperature (K), D (cm^2/s)
MORIYAMA1992_DATA = (
    np.array([997.0, 943.0, 913.0, 793.0, 737.0, 686.0]),
    np.array([2.5e-4, 4.2e-4, 2.8e-4, 2.2e-4, 2.1e-4, 1.5e-4]) * 1e-4,
)
# Fukada et al. (2005), Fig. 5, digitized in TMAP8: temperature (K), atom ratio (H/Li) Pa^-1/2
FUKADA2005_DATA = (
    np.array([900.5, 874.9, 849.9, 824.4, 799.3]),
    np.array([3.98e-3, 8.72e-3, 8.53e-3, 6.75e-3, 1.21e-2]),
)


def inverse(values):
    """1000 / x, with nan where x is zero, to convert between 1000/T and T for the top axis."""
    values = np.asarray(values, dtype=float)
    result = np.full_like(values, np.nan)
    mask = values != 0.0
    result[mask] = 1000.0 / values[mask]
    return result


def plot(models, ranges, labels, y_label, file_name, data=None):
    fig, ax = plt.subplots(figsize=(10.0, 6.0))
    colors = plt.get_cmap("tab10").colors
    color_of = {}
    for index, (name, function) in enumerate(models.items()):
        color = colors[index % len(colors)]
        color_of[name] = color
        temperature = np.linspace(*ranges[name], 200)
        ax.plot(
            1000.0 / temperature,
            [function(t) for t in temperature],
            linewidth=2.0,
            color=color,
            label=labels[name],
        )
    for name, (temperature, values, label) in (data or {}).items():
        ax.scatter(
            1000.0 / temperature,
            values,
            s=60,
            facecolors="none",
            edgecolors=color_of[name],
            linewidths=2.0,
            zorder=3,
            label=label,
        )
    ax.set_yscale("log")
    ax.set_xlabel(r"1000 / Temperature (K$^{-1}$)")
    ax.set_ylabel(y_label)
    ax.grid(visible=True, which="major", color="0.65", linestyle="--", alpha=0.3)
    ax.minorticks_on()
    top = ax.secondary_xaxis("top", functions=(inverse, inverse))
    top.set_xlabel("Temperature (K)")
    top.set_xticks([700.0, 800.0, 900.0, 1000.0, 1100.0, 1200.0, 1300.0])
    ax.legend(
        loc="upper left", bbox_to_anchor=(1.02, 1.0), borderaxespad=0.0, fontsize=9
    )
    fig.tight_layout()
    fig.savefig(FIG_DIR / file_name, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main():
    plt.rcParams.update({"font.size": 11, "legend.fontsize": 10})
    plot(
        ref.DIFFUSIVITY,
        DIFFUSIVITY_RANGES,
        DIFFUSIVITY_LABELS,
        r"$D$ (m$^2$/s)",
        "lithium_diffusivity_models.png",
        data={
            "Moriyama1992": (
                *MORIYAMA1992_DATA,
                "Moriyama1992, published values (Table 1)",
            )
        },
    )
    fukada_temperature, fukada_ratio = FUKADA2005_DATA
    plot(
        ref.SOLUBILITY,
        SOLUBILITY_RANGES,
        SOLUBILITY_LABELS,
        r"$K_s$ (atoms m$^{-3}$ Pa$^{-1/2}$)",
        "lithium_solubility_models.png",
        data={
            "Fukada2005Refit": (
                fukada_temperature,
                fukada_ratio * ref.atom_density(fukada_temperature),
                "Fukada2005, data of Fig. 5 (digitized)",
            )
        },
    )


if __name__ == "__main__":
    main()
