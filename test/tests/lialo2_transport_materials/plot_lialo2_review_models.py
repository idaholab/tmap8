#!/usr/bin/env python3

"""
Plot the gamma-LiAlO2 tritium diffusivity correlations implemented in TMAP8
(TritiumDiffusivityLiAlO2).

Intended use: regenerate the documentation figure that is included with `!media` in
TritiumDiffusivityLiAlO2.md. The script is a test of test/tests/lialo2_transport_materials, linked
from doc/content/source/materials/figures. Run it from any directory:

    python plot_lialo2_review_models.py

Output (written next to this script, or next to the symbolic link it is run through):
    lialo2_diffusivity_models.png  -- D (m^2/s) versus 1000/T, one curve per model

Each curve is drawn only over the documented temperature range of its model. The coefficients and
temperature ranges are read from include/materials/LiAlO2PropertyHelper.h (the switch statement in
diffusivityModelData), the unit conversion factor from include/materials/CeramicDiffusivityHelper.h
and the ideal gas constant from MOOSE's PhysicalConstants.h, so the figure cannot drift from the C++. Only the plot labels
and the functional form are defined here; if the header's struct or switch layout change, update
parse_model_cases accordingly.

The diffusivity is D = D0 exp(-Ea / (R T)), with T in K, Ea in J/mol and D in m^2/s.
"""

import ast
import math
import operator
import os
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# The figure is written next to the path the script is run from. MooseDocs runs it through the
# symbolic link in doc/content/source/materials/figures, so it ends up there, and next to the
# script when it is run as a test. The repository is found from the real location of the script.
FIG_DIR = Path(os.path.abspath(__file__)).parent
REPO_DIR = Path(__file__).resolve().parents[3]
HELPER_HEADER = REPO_DIR / "include" / "materials" / "LiAlO2PropertyHelper.h"
# Header defining the unit conversion factor shared by the ceramic diffusivity materials
SHARED_HEADER = REPO_DIR / "include" / "materials" / "CeramicDiffusivityHelper.h"


def moose_constants_header() -> Path:
    """
    Header defining PhysicalConstants::ideal_gas_constant: in the MOOSE submodule if it is checked
    out, otherwise in the MOOSE_DIR the application is built against.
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


# Plot labels and line styles, keyed by the model names used in LiAlO2PropertyHelper.h
LABELS = {
    "Okuno1986": "Okuno1986, bulk, crystal particles (6.1 µm radius)",
    "Bruning1982": "Bruning1982, effective, solidified-melt spheres (sample radius)",
}
LINE_STYLES = {"Okuno1986": "-", "Bruning1982": "--"}

_OPERATORS = {
    ast.Add: operator.add,
    ast.Sub: operator.sub,
    ast.Mult: operator.mul,
    ast.Div: operator.truediv,
}
_FUNCTIONS = {"exp": math.exp}


def evaluate_number(expression: str, names: dict | None = None) -> float:
    """
    Evaluate a C++ numeric expression such as `2.1e-5 * cm2_to_m2` or `std::exp(-5.78) *
    cm2_to_m2`, with optional named constants.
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
            and len(node.args) == 1
        ):
            return _FUNCTIONS[node.func.id](visit(node.args[0]))
        raise ValueError(f"Unsupported expression: {expression!r}")

    expression = expression.replace("std::", "").replace("PhysicalConstants::", "")
    return visit(ast.parse(expression.strip(), mode="eval"))


def parse_constant(header: Path, name: str, names: dict | None = None) -> float:
    """Read the numeric value of `const ... <name> = <expression>;` from a C++ header."""
    match = re.search(rf"\b{name}\s*=\s*([^;]+);", header.read_text())
    if match is None:
        raise ValueError(f"Could not find {name} in {header}")
    return evaluate_number(match.group(1), names)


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


def parse_model_cases(names: dict) -> dict:
    """
    Read the cases of the diffusivityModelData switch in LiAlO2PropertyHelper.h. Each case returns
    `{{citation, min_T, max_T, note}, prefactor, activation_energy, Isotope::X, DiffusivityKind::Y}`.
    Returns {model name: {temp_range_k, prefactor, activation_j_mol, isotope, kind}}.
    """
    text = re.sub(r"/\*.*?\*/", "", HELPER_HEADER.read_text(), flags=re.S)
    text = re.sub(r"//[^\n]*", "", text)
    start = text.index("diffusivityModelData(const DiffusivityModel model)")
    body = text[start : text.index("mooseError(", start)]

    models = {}
    for chunk in re.split(r"\bcase\s+DiffusivityModel::", body)[1:]:
        name = chunk.split(":", 1)[0].strip()
        open_brace = re.search(r"\breturn\s*\{", chunk).end() - 1
        close_brace = match_bracket(chunk, open_brace)
        fields = split_top_level(chunk[open_brace + 1 : close_brace])
        metadata = split_top_level(fields[0].strip()[1:-1])
        models[name] = {
            "temp_range_k": (
                evaluate_number(metadata[1], names),
                evaluate_number(metadata[2], names),
            ),
            "prefactor": evaluate_number(fields[1], names),
            "activation_j_mol": evaluate_number(fields[2], names),
            "isotope": fields[3].split("::")[-1],
            "kind": fields[4].split("::")[-1],
        }
    return models


def plot_diffusivity(models: dict, ideal_gas_constant: float):
    plt.rcParams.update(
        {
            "font.size": 11,
            "axes.labelsize": 11,
            "xtick.labelsize": 11,
            "ytick.labelsize": 11,
            "legend.fontsize": 10,
        }
    )
    fig, ax = plt.subplots(figsize=[6.5, 5.5])
    for name, model in models.items():
        temperature = np.linspace(*model["temp_range_k"], 250)
        diffusivity = model["prefactor"] * np.exp(
            -model["activation_j_mol"] / (ideal_gas_constant * temperature)
        )
        ax.plot(
            1000.0 / temperature,
            diffusivity,
            LINE_STYLES[name],
            linewidth=2.0,
            label=LABELS[name],
        )

    ax.set_yscale("log")
    ax.set_xlabel(r"1000 / Temperature (K$^{-1}$)")
    ax.set_ylabel(r"$D$ (m$^2$/s)")
    ax.grid(visible=True, which="major", color="0.65", linestyle="--", alpha=0.3)
    ax.minorticks_on()

    def inverse(x):
        x = np.asarray(x, dtype=float)
        result = np.full_like(x, np.nan)
        mask = x != 0.0
        result[mask] = 1000.0 / x[mask]
        return result

    secax = ax.secondary_xaxis("top", functions=(inverse, inverse))
    secax.set_xlabel("Temperature (K)")
    ticks = [650.0, 750.0, 850.0, 950.0, 1050.0, 1150.0]
    secax.set_xticks(ticks)
    secax.set_xticklabels([f"{tick:.0f}" for tick in ticks])

    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.15),
        borderaxespad=0.0,
        ncol=1,
    )
    fig.tight_layout()
    fig.savefig(FIG_DIR / "lialo2_diffusivity_models.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def main():
    ideal_gas_constant = parse_constant(moose_constants_header(), "ideal_gas_constant")
    names = {
        "ideal_gas_constant": ideal_gas_constant,
        "cm2_to_m2": parse_constant(SHARED_HEADER, "cm2_to_m2"),
    }
    models = parse_model_cases(names)
    if set(models) != set(LABELS):
        raise ValueError(
            f"Models in the header {sorted(models)} differ from the labels {sorted(LABELS)}"
        )
    plot_diffusivity(models, ideal_gas_constant)


if __name__ == "__main__":
    main()
