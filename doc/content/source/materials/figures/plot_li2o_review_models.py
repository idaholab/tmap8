#!/usr/bin/env python3

"""
Plot the Li$_2$O hydrogen isotope diffusivity and solubility correlations implemented in
TMAP8 (TritiumDiffusivityLi2O and TritiumSolubilityLi2O).

Intended use: regenerate the two documentation figures that are included with `!media` in
TritiumDiffusivityLi2O.md and TritiumSolubilityLi2O.md. Because it utilizes information from
include/materials/Li2OPropertyHelper.h directly, it can be run from any location in the repository.

Outputs (written next to this script):
    li2o_diffusivity_models.png  -- D (m^2/s) versus 1000/T, one curve per model
    li2o_solubility_models.png   -- K_s (atoms m^-3 Pa^-1/2) versus 1000/T, one curve per model

Each curve is drawn only over the documented temperature range of its model. The coefficients and
temperature ranges are read from include/materials/Li2OPropertyHelper.h (the switch statements in
diffusivityModelData and publishedSolubilityFit), the coefficients of the temperature-dependent
Li2O lattice parameter a_0(T) from the same header,
the standard atmosphere from include/utils/TMAP8PhysicalConstants.h and the ideal gas constant from
MOOSE's PhysicalConstants.h, so the figures cannot drift from the C++. Only the plot labels and the
functional forms are defined here; if the header's structs or switch layout change, update
parse_helper_header accordingly.

The diffusivity is D = D0 exp(-Ea / (R T)), with temperatures in K, activation energies in J/mol and
D in m^2/s. The O'Hira et al. (1989) solubilities are computed from the published fit,
log10(K) = a / T + b with K = sqrt(P_atm) / X (X the atom fraction), converted as in
Li2OPropertyHelper::convertSolubilityFit and computeSolubility to
K_s = N_at(T) 10^-(a / T + b) / sqrt(atm_to_Pa), such that C = K_s sqrt(P) with C in atoms/m^3 and
P in Pa. N_at(T) = 12 / a_0(T)^3 is the atom density of Li2O, with a_0(T) the linear fit to the
lattice parameter of Farley et al. (1991) (Li2OPropertyHelper::li2oAtomDensity).
"""

import ast
import math
import operator
import os
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import gridspec

SCRIPT_DIR = Path(__file__).resolve().parent
FIG_DIR = SCRIPT_DIR
REPO_DIR = SCRIPT_DIR.parents[4]
HELPER_HEADER = REPO_DIR / "include" / "materials" / "Li2OPropertyHelper.h"
# Header defining the unit conversion factor shared by the ceramic diffusivity materials
SHARED_HEADER = REPO_DIR / "include" / "materials" / "CeramicDiffusivityHelper.h"


def moose_constants_header() -> Path:
    """
    Header defining PhysicalConstants::ideal_gas_constant, which Li2OPropertyHelper.h uses through
    TMAP8PhysicalConstants.h: in the MOOSE submodule if it is checked out, otherwise in the
    MOOSE_DIR the application is built against.
    """
    relative = Path("modules") / "misc" / "include" / "utils" / "PhysicalConstants.h"
    candidates = [REPO_DIR / "moose" / relative]
    if "MOOSE_DIR" in os.environ:
        candidates.append(Path(os.environ["MOOSE_DIR"]) / relative)
    for candidate in candidates:
        if candidate.is_file():
            return candidate
    raise FileNotFoundError(
        "Could not find PhysicalConstants.h in: " + ", ".join(map(str, candidates))
    )


CONSTANTS_HEADER = moose_constants_header()
# Header defining PhysicalConstants::atm_to_Pa
TMAP8_CONSTANTS_HEADER = REPO_DIR / "include" / "utils" / "TMAP8PhysicalConstants.h"

# Plot labels, keyed by the model names used in Li2OPropertyHelper.h
DIFFUSIVITY_LABELS = {
    "Ohira1989": "Ohira1989, unirradiated",
    "Tanifuji1987": "Tanifuji1987, neutron-irradiated",
    "Kurasawa1991": "Kurasawa1991, in-situ",
    "Bruning1982": "Bruning1982, neutron-irradiated spheres",
    "Billone1992": "Billone1992, TIARA fit of single-crystal data",
    "Kudo1985Fluence5e15": r"Kudo1985Fluence5e15, powder, $5.4 \times 10^{15}$ n/cm$^2$",
    "Kudo1985Fluence8e16": r"Kudo1985Fluence8e16, powder, $8.1 \times 10^{16}$ n/cm$^2$",
    "Kudo1985Fluence9e17": r"Kudo1985Fluence9e17, powder, $8.9 \times 10^{17}$ n/cm$^2$",
    "Kudo1985Pellet": r"Kudo1985Pellet, sintered pellet, $5.4 \times 10^{15}$ n/cm$^2$",
    "Terai1988Grain": "Terai1988Grain, irradiated polycrystal grain",
    "Terai1988GrainBoundary": "Terai1988GrainBoundary, irradiated polycrystal",
    "Katsuta1983Hydrogen": "Katsuta1983Hydrogen, protium, sintered pellet",
    "Katsuta1983Deuterium": "Katsuta1983Deuterium, deuterium, sintered pellet",
}

# The diffusivity figure has one panel per kind of specimen, so that each panel has few curves:
# (title, models in the order of their colors).
DIFFUSIVITY_PANELS = [
    (
        "Single crystals",
        ["Ohira1989", "Tanifuji1987", "Kurasawa1991", "Bruning1982", "Billone1992"],
    ),
    (
        "Irradiated crystal powder and sintered pellet (Kudo and Okuno, 1985)",
        [
            "Kudo1985Fluence5e15",
            "Kudo1985Fluence8e16",
            "Kudo1985Fluence9e17",
            "Kudo1985Pellet",
        ],
    ),
    (
        "Sintered polycrystals",
        [
            "Terai1988Grain",
            "Terai1988GrainBoundary",
            "Katsuta1983Hydrogen",
            "Katsuta1983Deuterium",
        ],
    ),
]

# Line style per kind of diffusivity (CeramicDiffusivity::DiffusivityKind)
KIND_LINE_STYLES = {"bulk": "-", "effective": "--", "grain_boundary": ":"}

# Line style per measured isotope of the solubility models
ISOTOPE_LINE_STYLES = {"H": "-", "D": "--", "T": "-."}

SOLUBILITY_LABELS = {
    "Ohira1989Tritium": "Ohira1989Tritium, unirradiated single crystal",
    "Ohira1989Hydrogen": "Ohira1989Hydrogen, unirradiated single crystal",
    "Katsuta1983Hydrogen": "Katsuta1983Hydrogen, sintered pellet",
    "Katsuta1983Deuterium": "Katsuta1983Deuterium, sintered pellet",
    "Billone1992": "Billone1992, TIARA, single crystal, $P_{H_2} < 200$ Pa",
}


def evaluate_number(expression: str, names: dict | None = None) -> float:
    """
    Evaluate a C++ numeric expression such as `450.0 + 273.15`, `std::exp(-5.93) * cm2_to_m2` or
    `std::pow(10.0, -4.4) * cm2_to_m2`, with optional named constants.
    """
    names = names or {}

    def visit(node):
        if isinstance(node, ast.Expression):
            return visit(node.body)
        if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)):
            return float(node.value)
        if isinstance(node, ast.Name) and node.id in names:
            return float(names[node.id])
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.USub, ast.UAdd)):
            value = visit(node.operand)
            return -value if isinstance(node.op, ast.USub) else value
        if isinstance(node, ast.BinOp) and type(node.op) in _OPERATORS:
            return _OPERATORS[type(node.op)](visit(node.left), visit(node.right))
        if (
            isinstance(node, ast.Call)
            and isinstance(node.func, ast.Name)
            and node.func.id in _FUNCTIONS
        ):
            return _FUNCTIONS[node.func.id](*[visit(arg) for arg in node.args])
        raise ValueError(
            f"Unsupported expression in {HELPER_HEADER.name}: {expression!r}"
        )

    expression = expression.replace("std::", "").replace("PhysicalConstants::", "")
    return visit(ast.parse(expression.strip(), mode="eval"))


_OPERATORS = {
    ast.Add: operator.add,
    ast.Sub: operator.sub,
    ast.Mult: operator.mul,
    ast.Div: operator.truediv,
}
_FUNCTIONS = {"exp": math.exp, "pow": math.pow, "sqrt": math.sqrt}


def parse_constant(header: Path, name: str) -> float:
    """Read the numeric value of `const ... <name> = <number>;` from a C++ header."""
    match = re.search(rf"\b{name}\s*=\s*([^;]+);", header.read_text())
    if match is None:
        raise ValueError(f"Could not find {name} in {header}")
    return evaluate_number(match.group(1))


def split_top_level(text: str) -> list:
    """Split on commas that are outside parentheses, braces and string literals."""
    parts, depth, current, in_string, escaped = [], 0, [], False, False
    for char in text:
        if in_string:
            current.append(char)
            if escaped:
                escaped = False
            elif char == "\\":
                escaped = True
            elif char == '"':
                in_string = False
            continue
        if char == '"':
            in_string = True
        elif char in "({":
            depth += 1
        elif char in ")}":
            depth -= 1
        elif char == "," and depth == 0:
            parts.append("".join(current).strip())
            current = []
            continue
        current.append(char)
    if "".join(current).strip():
        parts.append("".join(current).strip())
    return parts


def match_bracket(text: str, start: int) -> int:
    """
    Return the index of the bracket closing the parenthesis or brace at `start`, ignoring string
    literals.
    """
    depth, in_string, escaped = 0, False, False
    for index in range(start, len(text)):
        char = text[index]
        if in_string:
            if escaped:
                escaped = False
            elif char == "\\":
                escaped = True
            elif char == '"':
                in_string = False
            continue
        if char == '"':
            in_string = True
        elif char in "({":
            depth += 1
        elif char in ")}":
            depth -= 1
            if depth == 0:
                return index
    raise ValueError(f"Unbalanced brackets in {HELPER_HEADER.name}")


def parse_model_cases(header: Path, function: str, enum: str, names: dict) -> dict:
    """
    Read the `case <enum>::<Name>: return {{citation, min_T, max_T, note}, field, ...};` entries of
    the switch statement of `function` in a C++ header. Returns {model name: (min_T, max_T, [other
    fields as strings])}.
    """
    text = re.sub(r"/\*.*?\*/", "", header.read_text(), flags=re.S)
    text = re.sub(r"//[^\n]*", "", text)
    start = text.index(f"{function}(")
    body = text[start : text.index("mooseError(", start)]

    models = {}
    for chunk in re.split(rf"\bcase\s+{enum}::", body)[1:]:
        name = chunk.split(":", 1)[0].strip()
        returned = re.search(r"\breturn\s*\{", chunk)
        if returned is None:
            # A case that shares the return statement of the next case or converts another fit
            continue
        open_brace = returned.end() - 1
        close_brace = match_bracket(chunk, open_brace)
        fields = split_top_level(chunk[open_brace + 1 : close_brace])
        metadata = split_top_level(fields[0].strip()[1:-1])
        models[name] = (
            evaluate_number(metadata[1], names),
            evaluate_number(metadata[2], names),
            fields[1:],
        )
    return models


def build_models():
    """
    Combine the coefficients parsed from the C++ header with the plot labels defined here.

    Each diffusivity model returns `{metadata, prefactor, activation_energy, Isotope::X,
    DiffusivityKind::Y}` in diffusivityModelData. The O'Hira et al. (1989) solubility models
    return `{metadata, a, b, Isotope::X}` in publishedSolubilityFit, converted as in
    convertSolubilityFit, and the others `{metadata, prefactor, activation_energy, Isotope::X,
    SolubilityBasis::Y}` in solubilityModelData.
    """
    names = {"ideal_gas_constant": R, "cm2_to_m2": CM2_TO_M2, "atm_to_Pa": ATM_TO_PA}
    diffusivity = parse_model_cases(
        HELPER_HEADER, "diffusivityModelData", "DiffusivityModel", names
    )
    solubility = {}
    for name, (t_min, t_max, fields) in parse_model_cases(
        HELPER_HEADER, "publishedSolubilityFit", "SolubilityModel", names
    ).items():
        a, b = (evaluate_number(field, names) for field in fields[:2])
        solubility[name] = (
            t_min,
            t_max,
            10.0 ** (-b) / math.sqrt(ATM_TO_PA),
            a * R * math.log(10.0),
            fields[2].split("::")[-1],
            "lattice_atom",
        )
    for name, (t_min, t_max, fields) in parse_model_cases(
        HELPER_HEADER, "solubilityModelData", "SolubilityModel", names
    ).items():
        solubility[name] = (
            t_min,
            t_max,
            evaluate_number(fields[0], names),
            evaluate_number(fields[1], names),
            fields[2].split("::")[-1],
            fields[3].split("::")[-1],
        )
    panel_models = [name for _, models in DIFFUSIVITY_PANELS for name in models]
    if (
        set(diffusivity) != set(DIFFUSIVITY_LABELS)
        or sorted(panel_models) != sorted(DIFFUSIVITY_LABELS)
        or set(solubility) != set(SOLUBILITY_LABELS)
    ):
        raise ValueError(
            f"Models in {HELPER_HEADER.name} do not match the labels in this script: "
            f"{sorted(diffusivity)} / {sorted(solubility)}"
        )
    diffusivity_models = {
        name: {
            "temp_range_k": (t_min, t_max),
            "prefactor_m2_s": evaluate_number(fields[0], names),
            "activation_j_mol": evaluate_number(fields[1], names),
            "isotope": fields[2].split("::")[-1],
            "kind": fields[3].split("::")[-1],
            "label": DIFFUSIVITY_LABELS[name],
        }
        for name, (t_min, t_max, fields) in diffusivity.items()
    }
    solubility_models = {
        name: {
            "temp_range_k": (t_min, t_max),
            "prefactor_pa": prefactor,
            "activation_j_mol": activation,
            "isotope": isotope,
            "basis": basis,
            "label": SOLUBILITY_LABELS[name],
        }
        for name, (
            t_min,
            t_max,
            prefactor,
            activation,
            isotope,
            basis,
        ) in solubility.items()
    }
    return diffusivity_models, solubility_models


R = parse_constant(CONSTANTS_HEADER, "ideal_gas_constant")  # J/mol/K
ATM_TO_PA = parse_constant(TMAP8_CONSTANTS_HEADER, "atm_to_Pa")  # Pa/atm
CM2_TO_M2 = parse_constant(SHARED_HEADER, "cm2_to_m2")  # m^2/cm^2
# Temperature-dependent lattice parameter a_0(T) = intercept + slope * T (m) of anti-fluorite Li2O
LI2O_LATTICE_INTERCEPT = parse_constant(
    HELPER_HEADER, "li2o_lattice_parameter_intercept"
)  # m
LI2O_LATTICE_SLOPE = parse_constant(
    HELPER_HEADER, "li2o_lattice_parameter_slope"
)  # m/K
LI2O_ATOMS_PER_UNIT_CELL = parse_constant(HELPER_HEADER, "li2o_atoms_per_unit_cell")
LI2O_ATOMS_PER_FORMULA_UNIT = parse_constant(
    HELPER_HEADER, "li2o_atoms_per_formula_unit"
)
DIFFUSIVITY_MODELS, SOLUBILITY_MODELS = build_models()


def apply_validation_style():
    plt.rcParams.update(
        {
            "font.size": 11,
            "axes.labelsize": 11,
            "xtick.labelsize": 11,
            "ytick.labelsize": 11,
            "legend.fontsize": 10,
        }
    )


def diffusivity_m2_s(
    prefactor_m2_s: float, activation_j_mol: float, temperature_k: np.ndarray
):
    return prefactor_m2_s * np.exp(-activation_j_mol / (R * temperature_k))


def li2o_atom_density(temperature_k: np.ndarray):
    """Atom density N_at(T) = 12 / a_0(T)^3 of Li2O (atoms/m^3), as Li2OPropertyHelper::li2oAtomDensity."""
    lattice_parameter = LI2O_LATTICE_INTERCEPT + LI2O_LATTICE_SLOPE * temperature_k
    return LI2O_ATOMS_PER_UNIT_CELL / lattice_parameter**3


def solubility_atoms_m3_pa0_5(model: dict, temperature_k: np.ndarray):
    """
    Sieverts solubility K_s = N(T) X_0 exp(-E_a / (R T)) (atoms m^-3 Pa^-1/2), such that
    C = K_s sqrt(P), where N(T) is the number density of lattice atoms or of Li2O formula units,
    as Li2OPropertyHelper::computeSolubility.
    """
    density = li2o_atom_density(temperature_k)
    if model["basis"] == "formula_unit":
        density = density / LI2O_ATOMS_PER_FORMULA_UNIT
    return (
        density
        * model["prefactor_pa"]
        * np.exp(-model["activation_j_mol"] / (R * temperature_k))
    )


def inverse_temperature_axis(temperature_k: np.ndarray):
    return 1000.0 / temperature_k


def temperature_from_inverse_axis(inverse_temperature):
    inverse_temperature = np.asarray(inverse_temperature)
    result = np.full_like(inverse_temperature, np.nan, dtype=float)
    mask = inverse_temperature != 0.0
    result[mask] = 1000.0 / inverse_temperature[mask]
    return result


def inverse_axis_from_temperature(temperature_k):
    temperature_k = np.asarray(temperature_k)
    result = np.full_like(temperature_k, np.nan, dtype=float)
    mask = temperature_k != 0.0
    result[mask] = 1000.0 / temperature_k[mask]
    return result


def add_temperature_top_axis(ax, temperature_ticks_k):
    secax = ax.secondary_xaxis(
        "top", functions=(temperature_from_inverse_axis, inverse_axis_from_temperature)
    )
    secax.set_xlabel("Temperature (K)")
    secax.set_xticks(temperature_ticks_k)
    secax.set_xticklabels([f"{tick:.0f}" for tick in temperature_ticks_k])
    return secax


def apply_axes_style(ax, xlabel: str, ylabel: str):
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.grid(visible=True, which="major", color="0.65", linestyle="--", alpha=0.3)
    ax.minorticks_on()


def order_legend_by_reference_y(line_info, reference_temperature_k: float):
    ordered = sorted(
        line_info,
        key=lambda item: np.interp(
            reference_temperature_k, item["temperature_k"], item["y_values"]
        ),
        reverse=True,
    )
    handles = [item["handle"] for item in ordered]
    labels = [item["label"] for item in ordered]
    return handles, labels


def plot_diffusivity():
    """One panel per kind of specimen, sharing the axes; line style by kind of diffusivity."""
    fig, axes = plt.subplots(
        len(DIFFUSIVITY_PANELS), 1, figsize=[6.5, 16.0], sharex=True, sharey=True
    )
    colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]

    for index, (ax, (title, names)) in enumerate(zip(axes, DIFFUSIVITY_PANELS)):
        for color, name in zip(colors, names):
            model = DIFFUSIVITY_MODELS[name]
            t_min, t_max = model["temp_range_k"]
            temperature = np.linspace(t_min, t_max, 250)
            diffusivity = diffusivity_m2_s(
                model["prefactor_m2_s"], model["activation_j_mol"], temperature
            )
            ax.plot(
                inverse_temperature_axis(temperature),
                diffusivity,
                KIND_LINE_STYLES[model["kind"]],
                color=color,
                linewidth=2.0,
                label=f"{model['label']} ({model['kind'].replace('_', ' ')}, "
                f"{model['isotope']})",
            )
        ax.set_yscale("log")
        apply_axes_style(ax, "", r"$D$ (m$^2$/s)")
        # Legend below the panel, clear of the curves and, for the last panel, of the x axis label
        last_panel = index == len(DIFFUSIVITY_PANELS) - 1
        legend = ax.legend(
            loc="upper center",
            bbox_to_anchor=(0.5, -0.14 if last_panel else -0.03),
            fontsize=8,
            title=title,
            title_fontsize=9,
            alignment="left",
            ncol=1,
        )
        legend.get_title().set_fontweight("bold")

    axes[-1].set_xlabel(r"1000 / Temperature (K$^{-1}$)")
    add_temperature_top_axis(axes[0], [600.0, 700.0, 800.0, 900.0, 1000.0, 1150.0])
    fig.tight_layout()
    fig.savefig(FIG_DIR / "li2o_diffusivity_models.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_solubility():
    fig = plt.figure(figsize=[6.5, 5.5])
    gs = gridspec.GridSpec(1, 1)
    ax = fig.add_subplot(gs[0])
    line_info = []

    for model in SOLUBILITY_MODELS.values():
        t_min, t_max = model["temp_range_k"]
        temperature = np.linspace(t_min, t_max, 250)
        inverse_temperature = inverse_temperature_axis(temperature)
        solubility = solubility_atoms_m3_pa0_5(model, temperature)
        label = f"{model['label']} ({model['isotope']})"
        (line,) = ax.plot(
            inverse_temperature,
            solubility,
            ISOTOPE_LINE_STYLES[model["isotope"]],
            linewidth=2.0,
            label=label,
        )
        line_info.append(
            {
                "handle": line,
                "label": label,
                "temperature_k": temperature,
                "y_values": solubility,
            }
        )

    ax.set_yscale("log")
    apply_axes_style(
        ax,
        r"1000 / Temperature (K$^{-1}$)",
        r"$K_s$ (atoms m$^{-3}$ Pa$^{-1/2}$)",
    )
    add_temperature_top_axis(
        ax, [400.0, 500.0, 600.0, 700.0, 800.0, 900.0, 1000.0, 1100.0]
    )
    handles, labels = order_legend_by_reference_y(line_info, 900.0)
    ax.legend(
        handles,
        labels,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.2),
        borderaxespad=0.0,
        ncol=1,
    )
    fig.tight_layout()
    fig.savefig(FIG_DIR / "li2o_solubility_models.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def main():
    apply_validation_style()
    plot_diffusivity()
    plot_solubility()


if __name__ == "__main__":
    main()
