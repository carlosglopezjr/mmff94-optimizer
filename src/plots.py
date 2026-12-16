# %%
import matplotlib.pyplot as plt
import numpy as np
from matplotlib_inline.backend_inline import set_matplotlib_formats

set_matplotlib_formats("png", bbox_inches=None)

categories = ["CYANAM01", "DESYOP", "DMEOXA01", "BIHKEI01","BIPDEJ02","FADMIG"]
set_a = [3.88, 21.93, 61.40, 107.36,242.39, 177.81]
set_b = [5.04, 19.48, 63.10, 150.79, 327.99, 255.54]

x = np.arange(len(categories))
width = 0.32

fig, ax = plt.subplots(figsize=(10, 5), dpi=150)

# Create bars
rects1 = ax.bar(
    x - width / 2, set_a, width,
    label="Steepest Descent",
    color="#4878A8"
)

rects2 = ax.bar(
    x + width / 2, set_b, width,
    label="Steepest Descent w/ GoldSec Search",
    color="#E09B65"
)

# Title and labels
ax.set_title(
    "Runtime Comparison of Molecular Geometric Optimization methods",
    fontsize=16,
    fontweight="bold",
    pad=20
)

ax.set_ylabel("Runtime (Mins)", fontsize=12)
ax.set_xticks(x)
ax.set_xticklabels(categories, fontsize=11)

# Display values above bars
ax.bar_label(rects1, padding=4, fontsize=10)
ax.bar_label(rects2, padding=4, fontsize=10)

# Remove unnecessary borders
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.spines["left"].set_visible(False)
ax.spines["bottom"].set_color("#AAAAAA")

# Add subtle gridlines
ax.set_axisbelow(True)
ax.yaxis.grid(True, linestyle="--", alpha=0.25)
ax.tick_params(axis="both", length=0)

# Legend
ax.legend(frameon=False, loc="upper right", ncol=2)

# Extra space above bars
ax.set_ylim(0, max(set_a + set_b) * 1.25)

plt.tight_layout(pad=3.0)
plt.show()
#MOl     Iterations. 
#DESYOP

# %%
import matplotlib.pyplot as plt
import numpy as np
from matplotlib_inline.backend_inline import set_matplotlib_formats

set_matplotlib_formats("png", bbox_inches=None)

categories = [
    "CYANAM01", "DESYOP", "DMEOXA01",
    "BIHKEI01", "BIPDEJ02", "FADMIG"
]

#non optimized values
set_a = np.array([
    -36.48458, 26.36673, 53.54773,
    -42.20055363, -70.07823003, 60.02740
])

#optimized values below
set_b = np.array([
    -36.49236988, 26.35430824, 53.01934,
    -42.60744919, -70.430537, 59.51991
])

# Calculate reduction in potential energy
delta_E = set_a - set_b

x = np.arange(len(categories))

fig, ax = plt.subplots(figsize=(10, 5), dpi=150)

# Create bars
rects = ax.bar(
    x, delta_E,
    width=0.45,
    color="#4878A8"
)

# Title and labels
ax.set_title(
    "Reduction in Potential Energy Following Geometry Optimization",
    fontsize=14,
    fontweight="bold",
    pad=20
)

ax.set_ylabel("Energy Reduction (kcal/mol)", fontsize=12)
ax.set_xlabel("Molecule", fontsize=12, labelpad=12)

ax.set_xticks(x)
ax.set_xticklabels(categories, fontsize=10)

# Display energy differences above bars
ax.bar_label(
    rects,
    fmt="%.4f",
    padding=5,
    fontsize=10
)

# Remove unnecessary borders
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.spines["left"].set_visible(False)
ax.spines["bottom"].set_color("#AAAAAA")

# Add subtle gridlines
ax.set_axisbelow(True)
ax.yaxis.grid(True, linestyle="--", alpha=0.25)
ax.tick_params(axis="both", length=0)

# Add space above bars
ax.set_ylim(
    min(0, min(delta_E) * 1.25),
    max(delta_E) * 1.25
)

plt.tight_layout(pad=3.0)
plt.show()
# %%
import matplotlib.pyplot as plt
import numpy as np
from matplotlib_inline.backend_inline import set_matplotlib_formats

set_matplotlib_formats("png", bbox_inches=None)

categories = ["CYANAM01", "DESYOP", "DMEOXA01",
              "BIHKEI01", "BIPDEJ02", "FADMIG"]

# Enter the number of atoms for each corresponding molecule
num_atoms = [5, 9, 14, 21, 23, 16]

set_a = [3.88, 21.93, 61.40, 107.36, 242.39, 177.81]
set_b = [5.04, 19.48, 63.10, 150.79, 327.99, 255.54]

fig, ax = plt.subplots(figsize=(10, 5), dpi=150)

# Create scatter plots
ax.scatter(
    num_atoms, set_a,
    label="Steepest Descent",
    color="#4878A8",
    s=70
)

ax.scatter(
    num_atoms, set_b,
    label="Steepest Descent w/ GoldSec Search",
    color="#E09B65",
    s=70
)

# Title and labels
ax.set_title(
    "Optimization Runtime as a Function of Molecular Size",
    fontsize=16,
    fontweight="bold",
    pad=20
)

ax.set_ylabel("Runtime (Mins)", fontsize=12)
ax.set_xlabel("Number of Atoms", fontsize=12)
ax.set_xticks(sorted(set(num_atoms)))

# Display molecule names above data points
for i, molecule in enumerate(categories):
    ax.annotate(
        molecule,
        (num_atoms[i], max(set_a[i], set_b[i])),
        xytext=(0, 10),
        textcoords="offset points",
        ha="center",
        fontsize=9
    )

# Remove unnecessary borders
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.spines["left"].set_visible(False)
ax.spines["bottom"].set_color("#AAAAAA")

# Add subtle gridlines
ax.set_axisbelow(True)
ax.yaxis.grid(True, linestyle="--", alpha=0.25)
ax.tick_params(axis="both", length=0)

# Legend
ax.legend(frameon=False, loc="upper left", ncol=2)

# Axis padding
ax.set_ylim(0, max(set_a + set_b) * 1.25)
ax.set_xlim(0, max(num_atoms) * 1.15)

plt.tight_layout(pad=3.0)
plt.show()

# %%
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

# Load previously calculated benchmark results
df_perturbed = pd.read_csv("../tests/combined_benchmark.csv")

df_original = pd.read_csv("../tests/combined_benchmark_original.csv")

# Calculate errors for both datasets
for df in [df_perturbed, df_original]:

    df["Error"] = df["CPP_Energy"] - df["RDKit_Energy"]

    df["Absolute_Error"] = np.abs(df["Error"])

# %%
print(df.head())
print(df.shape)
print(df.groupby("Molecule").size())
print(df.isna().sum())

summary = df.groupby("Molecule").agg(
    MAE=("Absolute_Error", "mean"),
    Median_Error=("Absolute_Error", "median"),
    Max_Error=("Absolute_Error", "max"),
    Mean_Error=("Error", "mean"),
    Std_Error=("Error", "std")
)

print(summary.round(6))
# %%
df["Displacement"] = df["FilePath"].apply(
    lambda path: float(Path(path).stem.split("_")[-2])
)

summary = df.groupby(
    ["Molecule", "Displacement"]
)["Absolute_Error"].mean().unstack()

print(summary.round(6))
# %%
fig, ax = plt.subplots(figsize=(10, 5), dpi=150)

for molecule, group in df.groupby("Molecule"):

    errors = group.groupby(
        "Displacement"
    )["Absolute_Error"].mean()

    ax.plot(
        errors.index,
        errors.values,
        marker="o",
        linewidth=2,
        label=molecule
    )

ax.set_title(
    "MMFF94 Energy Error as a Function of Coordinate Perturbation",
    fontsize=14,
    fontweight="bold",
    pad=20
)

ax.set_xlabel("Maximum Coordinate Perturbation (Å)", fontsize=12)
ax.set_ylabel("Mean Absolute Error (kcal/mol)", fontsize=12)

ax.set_xticks([0.01, 0.05, 0.10, 0.20])

ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

ax.grid(alpha=0.2, linestyle="--")
ax.legend(frameon=False)

plt.tight_layout(pad=3.0)
plt.show()
# %%

# %%
import matplotlib.pyplot as plt
import numpy as np

fig, ax = plt.subplots(figsize=(8, 8), dpi=150)

# Plot each molecule separately
for molecule, group in df_perturbed.groupby("Molecule"):

    ax.scatter(
        group["RDKit_Energy"],
        group["CPP_Energy"],
        label=molecule,
        s=25,
        alpha=0.65
    )

# Determine common axis limits
minimum = min(
    df_perturbed["RDKit_Energy"].min(),
    df_perturbed["CPP_Energy"].min()
)

maximum = max(
    df_perturbed["RDKit_Energy"].max(),
    df_perturbed["CPP_Energy"].max()
)

padding = (maximum - minimum) * 0.05

limits = [minimum - padding, maximum + padding]

# Plot diagonal line representing perfect agreement
ax.plot(
    limits,
    limits,
    linestyle="--",
    color="black",
    linewidth=1.5,
    alpha=0.6,
    label="Perfect Agreement"
)

# Title and labels
ax.set_title(
    "MMFF94 Energy Comparison Against RDKit",
    fontsize=16,
    fontweight="bold",
    pad=20
)

ax.set_xlabel("RDKit Energy (kcal/mol)", fontsize=12)
ax.set_ylabel("C++ Energy (kcal/mol)", fontsize=12)

# Maintain identical scales on both axes
ax.set_xlim(limits)
ax.set_ylim(limits)
ax.set_aspect("equal")

# Remove unnecessary borders
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

# Subtle gridlines
ax.set_axisbelow(True)
ax.grid(True, linestyle="--", alpha=0.20)
ax.tick_params(axis="both", length=0)

ax.legend(frameon=False, loc="upper left")

plt.tight_layout(pad=3.0)
plt.show()

# %%
#Used for benchmark_original results 
# %%
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

df = pd.read_csv("../tests/combined_benchmark_original.csv")

# Calculate errors
df["Error"] = df["CPP_Energy"] - df["RDKit_Energy"]
df["Absolute_Error"] = np.abs(df["Error"])

# Calculate overall statistics
mae = df["Absolute_Error"].mean()
median_error = df["Absolute_Error"].median()
max_error = df["Absolute_Error"].max()
mean_error = df["Error"].mean()
std_error = df["Error"].std()

rmse = np.sqrt(np.mean(df["Error"] ** 2))

r_squared = 1 - (
    np.sum(df["Error"] ** 2) /
    np.sum((df["RDKit_Energy"] - df["RDKit_Energy"].mean()) ** 2)
)

print(f"Total molecules: {len(df)}")
print(f"Mean Absolute Error: {mae:.8f}")
print(f"Median Absolute Error: {median_error:.8f}")
print(f"Maximum Absolute Error: {max_error:.8f}")
print(f"Mean Error: {mean_error:.8f}")
print(f"Standard Deviation: {std_error:.8f}")
print(f"RMSE: {rmse:.8f}")
print(f"R-squared: {r_squared:.8f}")

# %%
fig, ax = plt.subplots(figsize=(8, 8), dpi=150)

# Plot all molecules
ax.scatter(
    df["RDKit_Energy"],
    df["CPP_Energy"],
    color="#4878A8",
    s=35,
    alpha=0.75,
    label="Molecular geometries"
)

# Determine common axis limits
minimum = min(
    df["RDKit_Energy"].min(),
    df["CPP_Energy"].min()
)

maximum = max(
    df["RDKit_Energy"].max(),
    df["CPP_Energy"].max()
)

padding = (maximum - minimum) * 0.05
limits = [minimum - padding, maximum + padding]

# Perfect agreement line
ax.plot(
    limits,
    limits,
    linestyle="--",
    color="black",
    linewidth=1.5,
    alpha=0.6,
    label="Perfect Agreement"
)

# Display statistical metrics
statistics = (
    f"N = {len(df)}\n"
    f"MAE = {mae:.6f} kcal/mol\n"
    f"RMSE = {rmse:.6f} kcal/mol\n"
    f"$R^2$ = {r_squared:.6f}"
)

ax.text(
    0.05, 0.95,
    statistics,
    transform=ax.transAxes,
    fontsize=11,
    verticalalignment="top",
    bbox=dict(
        boxstyle="round",
        facecolor="white",
        edgecolor="lightgray",
        alpha=0.9
    )
)

ax.set_title(
    "MMFF94 Energy Comparison Against RDKit",
    fontsize=16,
    fontweight="bold",
    pad=20
)

ax.set_xlabel("RDKit Energy (kcal/mol)", fontsize=12)
ax.set_ylabel("C++ Energy (kcal/mol)", fontsize=12)

ax.set_xlim(limits)
ax.set_ylim(limits)
ax.set_aspect("equal")

ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

ax.set_axisbelow(True)
ax.grid(True, linestyle="--", alpha=0.20)
ax.tick_params(axis="both", length=0)

ax.legend(frameon=False, loc="lower right")
plt.tight_layout(pad=3.0)
plt.show()

# %%
#15 molecules with the largest errors 

# %%
worst_molecules = df.nlargest(
    15, "Absolute_Error"
).sort_values("Absolute_Error")

fig, ax = plt.subplots(figsize=(10, 6), dpi=150)

bars = ax.barh(
    worst_molecules["Molecule"],
    worst_molecules["Absolute_Error"],
    color="#4878A8",
    alpha=0.85
)

ax.bar_label(bars, fmt="%.4f", padding=5, fontsize=9)

ax.set_title(
    "Molecules with the Largest MMFF94 Energy Errors",
    fontsize=14,
    fontweight="bold",
    pad=20
)

ax.set_xlabel("Absolute Error (kcal/mol)", fontsize=12)
ax.set_ylabel("Molecule", fontsize=12)

ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

ax.set_axisbelow(True)
ax.grid(axis="x", alpha=0.2, linestyle="--")
ax.margins(x=0.2)

plt.tight_layout(pad=3.0)
plt.show()

# %%
