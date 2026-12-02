import matplotlib.pyplot as plt
import numpy as np
from matplotlib import gridspec
import os
import math
import pandas as pd

# This file recreates Figure 3 from M. Shimada, et al., Fus. Eng. Des., 136, 1161 (2018)
# Caption:
#     "Temperature profiles used in the modeling for 673, 873, and 973 K. The time constant of 1200 s
#      was used to simulate the cool-down process after the TPE plasma exposure. Thermal desorption
#      was simulated with the ramp rate (10 K/min) from 293 K to 1173 K and the temperature hold at
#      1173 K for 0.5 h from t = 12000 s to 19190 s."
# Deviations, adjustments, and definitions:
#     - Explicit hold times were not given in the figure, or the body text. Only, "slightly different
#       plasma exposure time was used to obtain the similar D ion fluence of 5.0 \times 10^25 m^{-2}
#       with the different ion flux densities in W53A, W55A, and W26A." So, assuming a constant TPE
#       exposure flux, the exposure time was determined by taking the fluence and dividing by the flux
#       from Table 1 in the article. This gave a very reasonable approximation to the Figure 3 data.
#     - Cool-down period in article figure seems to end at around 300 K, not 293 K. There is a visible
#       dip from the cool-down period into the ramp-up. Assuming 293 K is the ambient room temperature
#       for the purposes of Newton's law of cooling, the TDS ramp in the model is superimposed on the
#       cool-down curve rather than starting from a fixed temperature. Since the cool-down has not
#       fully decayed to 293 K by t = 12000 s (it is at about 300 K), this reproduces the ~300 K start
#       of the ramp seen in the figure while keeping the cool-down and ramp phases continuous.
#     - The ramp-to-hold transition is imposed in the input file with a min() against 1173 K rather
#       than a switch at a pre-computed ramp-end time. The hold therefore begins exactly when the ramp
#       reaches 1173 K (t ~ 17280 s, consistent with the 10 K/min rate and with the plateau in the
#       measured temperature history), and the ramp-to-hold transition is continuous regardless of
#       the time steps the solver takes.
#     - With the simulation ending at t = 19200 s, the hold at 1173 K lasts about 1920 s (0.53 h).
#       The article's stated TDS window (12000 s to 19190 s) and ramp rate together imply a hold of
#       1910 s, so the "0.5 h" quoted in the caption above is a rounded description of that
#       duration. The 19200 s end time also matches the extent of the digitized experimental data.

# Changes working directory to script directory (for consistent MooseDocs usage)
script_folder = os.path.dirname(__file__)
os.chdir(script_folder)

# Necessary parameters
initial_temperature = [673, 873, 973]  # K

file_base = "val-2i_temperature_history"

time_series = []
cooling_data = []

# Read TMAP8 simulation data
if "/tmap8/doc/" in script_folder.lower():  # if in documentation folder
    csv_folder = "../../../../test/tests/val-2i/gold/val-2i_673_out.csv"
else:  # if in test folder
    csv_folder = "./gold/val-2i_673_out.csv"
simulation_673_data = pd.read_csv(csv_folder)
simulation_time_673 = simulation_673_data["time"]
simulation_temperature_673 = simulation_673_data["temperature"]
time_series.append(simulation_time_673)
cooling_data.append(simulation_temperature_673)

if "/tmap8/doc/" in script_folder.lower():  # if in documentation folder
    csv_folder = "../../../../test/tests/val-2i/gold/val-2i_873_out.csv"
else:  # if in test folder
    csv_folder = "./gold/val-2i_873_out.csv"
simulation_873_data = pd.read_csv(csv_folder)
simulation_time_873 = simulation_873_data["time"]
simulation_temperature_873 = simulation_873_data["temperature"]
time_series.append(simulation_time_873)
cooling_data.append(simulation_temperature_873)

if "/tmap8/doc/" in script_folder.lower():  # if in documentation folder
    csv_folder = "../../../../test/tests/val-2i/gold/val-2i_973_out.csv"
else:  # if in test folder
    csv_folder = "./gold/val-2i_973_out.csv"
simulation_973_data = pd.read_csv(csv_folder)
simulation_time_973 = simulation_973_data["time"]
simulation_temperature_973 = simulation_973_data["temperature"]
time_series.append(simulation_time_973)
cooling_data.append(simulation_temperature_973)

fig = plt.figure(figsize=[6.5, 5.5])
gs = gridspec.GridSpec(1, 1)
ax = fig.add_subplot(gs[0])

for i in range(len(cooling_data)):
    label = "TMAP8 - " + str(initial_temperature[i]) + " K"
    ax.plot(time_series[i], cooling_data[i], linestyle="-", linewidth=4.0, label=label)

# Font sizes for labels and axes
SMALL_SIZE = 12
MEDIUM_SIZE = 14
BIGGER_SIZE = 16

ax.set_xlabel("Time [s]", weight="bold", fontsize=BIGGER_SIZE)
ax.set_ylabel("Temperature [K]", weight="bold", fontsize=BIGGER_SIZE)
ax.legend(loc="best", fontsize=SMALL_SIZE)
ax.set_xlim(left=0, right=20001)
start, end = ax.get_xlim()
ax.xaxis.set_ticks(np.arange(start, end, 5000))
ax.set_ylim(bottom=290, top=1200)
ax.minorticks_on()
ax.tick_params(
    axis="both",
    which="both",
    direction="out",
    bottom=True,
    top=True,
    left=True,
    right=True,
    labelsize=MEDIUM_SIZE,
)
plt.savefig(f"{file_base}.png", bbox_inches="tight", dpi=300)
plt.close(fig)
