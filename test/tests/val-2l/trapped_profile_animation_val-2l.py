"""
Animate mobile and trapped deuterium concentration profiles over the TDS ramp.

One animation is made for each case in CASES: the single-trap model (val-2l.i) and the Fit A
extension with two traps (val-2l_multi_trap.i). The layout has two panels per row:
  Row 0:          Mobile  – whole domain (0–200 µm) and near surface (0–1 µm)
  Row 1 + trap i: Trapped – bulk & near surface (0–7 µm) and near surface (0–1 µm)

The single-trap animation therefore has 2 x 2 panels, and the Fit A extension 3 x 2 panels.
A temperature-ramp axes sits above the panels; a marker tracks the current frame.
This script is modular, so add traps to a case in CASES to add rows of panels.
"""

import matplotlib.animation as animation
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import os
from pathlib import Path

# Changes working directory to script directory (for consistent MooseDocs usage)
script_folder = os.path.dirname(os.path.abspath(__file__))
os.chdir(script_folder)

# File paths
if "/tmap8/doc/" in script_folder.lower():  # if in documentation folder
    gold_dir = "../../../../test/tests/val-2l/gold"
else:  # if in test folder
    gold_dir = "./gold"

mobile_dir = f"{gold_dir}/deuterium_mobile_concentration_profile"
trapped_dir = f"{gold_dir}/deuterium_trapped_concentration_profile"

# Case definitions
# main_csv: scalar gold output, holding the time, temperature, trap depth and scaling factors
# prefix: start of the profile file names, "<prefix>_<variable>_profile_<output number>.csv"
# traps: one entry per trapped variable, with the name of the profile column ("variable"),
#   the panel title ("label"), the scalar column holding its trapped-to-mobile scaling factor
#   ("scale_column"), and the line color
CASES = {
    "single_trap": {
        "main_csv": "val-2l_out.csv",
        "prefix": "val-2l_out",
        "output_file": "val-2l_profile_animation.gif",
        "traps": [
            {
                "variable": "trapped_1",
                "label": "Trapped",
                "scale_column": "trap_per_free",
                "color": "darkorange",
            },
        ],
    },
    "multi_trap": {
        "main_csv": "val-2l_multi_trap_out.csv",
        "prefix": "val-2l_multi_trap_out",
        "output_file": "val-2l_multi_trap_profile_animation.gif",
        "traps": [
            {
                "variable": "trapped_1",
                "label": "Trap 1 (1.35 eV)",
                "scale_column": "trap_per_free",
                "color": "darkorange",
            },
            {
                "variable": "trapped_2",
                "label": "Trap 2 (1.07 eV)",
                "scale_column": "trap_per_free_2",
                "color": "seagreen",
            },
        ],
    },
}

# Animation settings
MOBILE_COL = "mobile"
FRAME_STRIDE = 1
FPS = 12
OUTPUT_DPI = 80
MAX_TIME = 3000.0  # s; the sample is empty of deuterium after the primary TDS peak

# Figure layout, in inches. Every row of panels adds ROW_HEIGHT to the figure height. The values
# give the original 9 x 6.75 inch figure for the two rows of the single-trap case.
FIGURE_WIDTH = 9
TOP_MARGIN = 0.2025
TEMPERATURE_HEIGHT = 0.6075
TEMPERATURE_GAP = 0.405
BOTTOM_MARGIN = 0.4725
ROW_HEIGHT = 2.53125

COLOR_MOBILE = "steelblue"
COLOR_TRAP_BOUNDARY = "black"


# Helpers


def detect_value_column(df, hint):
    cols = list(df.columns)
    if hint in cols:
        return hint
    matches = [c for c in cols if hint in c]
    if matches:
        return matches[0]
    candidates = [c for c in cols if c not in ("x", "id")]
    if candidates:
        print(f"  Warning: '{hint}' not found; using '{candidates[0]}'.")
        return candidates[0]
    raise KeyError(f"Cannot find value column in {cols}; expected '{hint}'.")


def profile_number(path):
    """Return the output number at the end of a profile CSV filename."""
    return int(path.stem.rsplit("_", maxsplit=1)[-1])


def find_profile_files(directory, prefix, variable):
    """Return the profile CSVs of one variable, sorted by output number."""
    files = sorted(
        directory.glob(f"{prefix}_{variable}_profile_*.csv"), key=profile_number
    )
    if not files:
        raise FileNotFoundError(
            f"No '{prefix}_{variable}_profile_*.csv' files found in '{directory}'.\n"
            "Check that the VectorPostprocessor output block is active in the input file."
        )
    return files


def load_profile_series(files, col_hint, scale=1.0):
    xs, cs = [], []
    col_name = None
    for f in files:
        df = pd.read_csv(f, skipinitialspace=True).sort_values("x")
        if col_name is None:
            col_name = detect_value_column(df, col_hint)
        xs.append(df["x"].values)
        cs.append(df[col_name].values * scale)
    return xs, cs


def select_profile_inputs(case, all_times, frame_stride, max_time):
    """Return completed-timestep profiles and matching scalar-output rows.

    The profile files are returned as one list for the mobile variable and a list of lists
    for the trapped variables, in the order of case["traps"].
    """
    all_files = {
        "mobile": find_profile_files(Path(mobile_dir), case["prefix"], "mobile")
    }
    for trap in case["traps"]:
        all_files[trap["variable"]] = find_profile_files(
            Path(trapped_dir), case["prefix"], trap["variable"]
        )

    mobile_files = all_files["mobile"]
    mobile_numbers = [profile_number(path) for path in mobile_files]
    for variable, files in all_files.items():
        if [profile_number(path) for path in files] != mobile_numbers:
            raise ValueError(
                f"The profile files of '{variable}' and of the mobile species must "
                "have matching output numbers."
            )

    invalid_numbers = [
        number for number in mobile_numbers if number < 0 or number >= len(all_times)
    ]
    if invalid_numbers:
        raise ValueError(
            "Profile output numbers do not map to rows in "
            f"'{case['main_csv']}': {invalid_numbers}."
        )

    # Profile 0000 is the initial state. Completed timesteps begin at 0001,
    # which maps directly to row 1 of the scalar-output arrays.
    available = np.array([number for number in mobile_numbers if number > 0])
    if max_time is not None:
        available = available[all_times[available] <= max_time]
    if not available.size:
        raise ValueError("No profile frames satisfy the requested maximum time.")

    complete_series = np.array_equal(available, np.arange(1, available[-1] + 1))
    if complete_series:
        selected = available[::frame_stride]
        # Always include the last available state at or before max_time.
        if selected[-1] != available[-1]:
            selected = np.append(selected, available[-1])
    else:
        # A sparse gold directory already contains the selected animation frames.
        # Use each available profile instead of applying the stride a second time.
        selected = available

    selected_files = {}
    for variable, files in all_files.items():
        file_by_number = dict(zip(mobile_numbers, files))
        selected_files[variable] = [file_by_number[number] for number in selected]
    return (
        selected_files["mobile"],
        [selected_files[trap["variable"]] for trap in case["traps"]],
        selected,
        len(all_times) - 1,
    )


def relative_input_paths(case, mobile_files, trapped_files):
    """Return paths suitable for the TestHarness csvdiff parameter.

    The scalar CSV comes first, then the mobile profiles, then the profiles of each trap.
    """
    gold_path = Path(gold_dir)
    return [
        case["main_csv"],
        *(str(path.relative_to(gold_path)) for path in mobile_files),
        *(
            str(path.relative_to(gold_path))
            for files in trapped_files
            for path in files
        ),
    ]


def global_ylim(c_series, x_series, x_min, x_max, pad=0.08):
    masked = [c[(x >= x_min) & (x <= x_max)] for c, x in zip(c_series, x_series)]
    g_max = max((v.max() for v in masked if v.size), default=0.0)
    return 0.0, max(g_max * (1.0 + pad), 1e-30)


def region_mask(x, x_min, x_max):
    return (x >= x_min) & (x <= x_max)


# Main


def build_panels(traps):
    """Return the panel definitions: a mobile row, then one row for each trap.

    Each entry: (row, col, series name, title, x_min, x_max)
    """
    panels = [
        (0, 0, "mobile", "Mobile – whole domain", 0.0, 200.0),
        (0, 1, "mobile", "Mobile – near surface", 0.0, 1.0),
    ]
    for i, trap in enumerate(traps, start=1):
        panels += [
            (
                i,
                0,
                trap["variable"],
                f"{trap['label']} – bulk & near surface",
                0.0,
                7.0,
            ),
            (i, 1, trap["variable"], f"{trap['label']} – near surface", 0.0, 1.0),
        ]
    return panels


def build_animation(
    case,
    show=False,
    frame_stride=FRAME_STRIDE,
    fps=FPS,
    dpi=OUTPUT_DPI,
    max_time=MAX_TIME,
    list_selected_files=False,
):
    main_csv = f"{gold_dir}/{case['main_csv']}"
    output_file = case["output_file"]
    traps = case["traps"]
    panels = build_panels(traps)
    n_rows = 1 + len(traps)

    if frame_stride < 1:
        raise ValueError("frame_stride must be at least 1.")
    if fps <= 0:
        raise ValueError("fps must be positive.")
    if dpi <= 0:
        raise ValueError("dpi must be positive.")
    if max_time is not None and max_time < 0:
        raise ValueError("max_time must be nonnegative.")

    # Scalar CSV for time and temperature
    main_df = pd.read_csv(main_csv)
    required_columns = {"time", "temperature", "trap_depth"} | {
        trap["scale_column"] for trap in traps
    }
    missing_columns = required_columns.difference(main_df.columns)
    if missing_columns:
        raise KeyError(
            f"Missing required columns in '{main_csv}': "
            f"{', '.join(sorted(missing_columns))}"
        )

    all_times = main_df["time"].values
    all_temps = main_df["temperature"].values
    trap_boundary = main_df["trap_depth"].iloc[0]

    mobile_files, trapped_files, scalar_rows, total_profiles = select_profile_inputs(
        case, all_times, frame_stride, max_time
    )
    if list_selected_files:
        print(" ".join(relative_input_paths(case, mobile_files, trapped_files)))
        return

    # Read only the profiles that will become GIF frames. Each trapped profile is scaled by
    # the trapped-to-mobile scaling factor of its own trap.
    mob_xs, mob_cs = load_profile_series(mobile_files, MOBILE_COL, scale=1.0)
    series = {"mobile": (mob_xs, mob_cs, COLOR_MOBILE)}
    for trap, files in zip(traps, trapped_files):
        trap_per_free = main_df[trap["scale_column"]].iloc[0]
        xs, cs = load_profile_series(files, trap["variable"], scale=trap_per_free)
        series[trap["variable"]] = (xs, cs, trap["color"])
    selected_times = all_times[scalar_rows]
    selected_temps = all_temps[scalar_rows]
    n_frames = len(mob_xs)
    time_limit = "none" if max_time is None else f"{max_time:g} s"
    print(
        f"Using {n_frames} of {total_profiles} completed-timestep profile frames "
        f"(stride={frame_stride}, max_time={time_limit})."
    )

    def frame_metadata(i):
        return selected_times[i], selected_temps[i]

    frame_indices = range(n_frames)

    # Figure: temperature ramp on top, one row of two panels for the mobile species and for each
    # trap below. The height grows with the number of rows, so each row stays about the same size
    # (the spacing between rows is a fraction of the row height, so rows shrink slightly).
    figure_height = (
        TOP_MARGIN
        + TEMPERATURE_HEIGHT
        + TEMPERATURE_GAP
        + n_rows * ROW_HEIGHT
        + BOTTOM_MARGIN
    )
    fig = plt.figure(figsize=(FIGURE_WIDTH, figure_height))
    temp_ax = fig.add_axes(
        [
            0.10,
            1 - (TOP_MARGIN + TEMPERATURE_HEIGHT) / figure_height,
            0.82,
            TEMPERATURE_HEIGHT / figure_height,
        ]
    )
    gs = fig.add_gridspec(
        n_rows,
        2,
        left=0.10,
        right=0.92,
        top=1 - (TOP_MARGIN + TEMPERATURE_HEIGHT + TEMPERATURE_GAP) / figure_height,
        bottom=BOTTOM_MARGIN / figure_height,
        hspace=0.45,
        wspace=0.35,
    )
    axes = gs.subplots()

    # Temperature ramp axes
    temperature_mask = np.ones(len(all_times), dtype=bool)
    if max_time is not None:
        temperature_mask = all_times <= max_time
    plotted_times = all_times[temperature_mask]
    plotted_temps = all_temps[temperature_mask]
    temp_ax.plot(plotted_times, plotted_temps, color="firebrick", linewidth=1.5)
    (temp_marker,) = temp_ax.plot(
        selected_times[0],
        selected_temps[0],
        "o",
        color="firebrick",
        markersize=6,
        zorder=5,
    )
    temp_ax.set_xlim(plotted_times[0], plotted_times[-1])
    temp_ax.set_ylim(plotted_temps.min() * 0.95, plotted_temps.max() * 1.05)
    temp_ax.set_xlabel("Time (s)", fontsize=8)
    temp_ax.set_ylabel("T (K)", fontsize=8)
    temp_ax.tick_params(labelsize=7)
    temp_ax.grid(True, linestyle="--", alpha=0.35)
    state_text = temp_ax.text(
        0.99,
        0.08,
        "",
        transform=temp_ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=8,
    )

    # Concentration panels
    lines = {}

    for row, col, species, label, xlo, xhi in panels:
        xs, cs, color = series[species]
        ax = axes[row, col]

        ylim = global_ylim(cs, xs, xlo, xhi)
        mask = region_mask(xs[0], xlo, xhi)
        (ln,) = ax.plot(xs[0][mask], cs[0][mask], color=color, linewidth=1.6)
        lines[(row, col)] = ln

        ax.set_xlim(xlo, xhi)
        ax.set_ylim(*ylim)
        ax.set_title(label, fontsize=9, pad=4)
        ax.set_xlabel("Position (µm)", fontsize=8)
        ax.set_ylabel("Concentration (at·µm⁻³)", fontsize=8)
        ax.grid(True, linestyle="--", alpha=0.35)
        ax.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))

        if xlo <= trap_boundary <= xhi:
            ax.axvline(
                trap_boundary,
                color=COLOR_TRAP_BOUNDARY,
                linestyle=":",
                linewidth=1.1,
                label=f"Trap edge ({trap_boundary} µm)",
            )
            legend_location = "upper left" if xhi == 1.0 else "upper right"
            ax.legend(fontsize=7, loc=legend_location)

    # Animation update
    def update(frame):
        time, temperature = frame_metadata(frame)
        temp_marker.set_data([time], [temperature])
        state_text.set_text(f"t = {time:.0f} s, T = {temperature:.1f} K")

        for row, col, species, _, xlo, xhi in panels:
            xs, cs, _ = series[species]
            mask = region_mask(xs[frame], xlo, xhi)
            lines[(row, col)].set_data(xs[frame][mask], cs[frame][mask])

        return list(lines.values()) + [temp_marker, state_text]

    ani = animation.FuncAnimation(
        fig,
        update,
        frames=frame_indices,
        interval=1000 / fps,
        blit=True,
    )

    if show:
        plt.show()
    else:
        print(f"Saving animation to {output_file} …")
        ani.save(output_file, writer="pillow", fps=fps, dpi=dpi)
        print("Done.")

    plt.close(fig)


# ========================== Animation call ========================== #

for case in CASES.values():
    build_animation(case)
