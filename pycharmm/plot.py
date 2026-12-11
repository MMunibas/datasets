#!/usr/bin/env python3

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# ============================================================
# File paths
# ============================================================
high_charmm_file = "review_summed_pycharmm_formation_energy.dat"
low_charmm_file  = "low_summed_pycharmm_formation_energy.dat" #low_summed_pycharmm_formation_energy.dat

high_orca_file = "dim_sums-formation.dat"
low_orca_file  = "low_acetone-dimer_cluster_sums.dat"

high_output_file = "cor_high.dat"
low_output_file  = "cor_low.dat"

HARTREE_TO_KCAL = 627.509

# ============================================================
# Plot settings
# ============================================================
x_min, x_max = -95, -65
y_min, y_max = -95, -65


# ============================================================
# Control number of major ticks
# ============================================================
output_figure = "correlation_scatter_high_low.png"


# ============================================================
# Function to load and compare one CHARMM file with one ORCA file
# ============================================================
def load_dataset(charmm_file, orca_file, output_file, label):
    # ------------------------------------------------------------
    # Load CHARMM dimer-sum formation energies
    # Expected:
    # Cluster_ID    Energy_kcal_per_mol
    # ------------------------------------------------------------
    charmm_data = np.loadtxt(charmm_file, skiprows=2, dtype=str)

    charmm_dict = {
        row[0]: float(row[1])
        for row in charmm_data
    }

    # ------------------------------------------------------------
    # Load ORCA dimer-sum formation energies
    # Expected:
    # Cluster_ID    Energy_Hartree
    # ------------------------------------------------------------
    orca_data = np.loadtxt(orca_file, skiprows=2, dtype=str)

    orca_dict = {
        row[0]: float(row[1]) * HARTREE_TO_KCAL
        for row in orca_data
    }

    # ------------------------------------------------------------
    # Match cluster IDs
    # ------------------------------------------------------------
    common_ids = sorted(set(charmm_dict.keys()) & set(orca_dict.keys()))

    if len(common_ids) == 0:
        raise ValueError(f"No matching cluster IDs found for {label}.")

    charmm_energies = np.array([charmm_dict[cid] for cid in common_ids])
    orca_energies = np.array([orca_dict[cid] for cid in common_ids])

    # ------------------------------------------------------------
    # Save matched data
    # ------------------------------------------------------------
    with open(output_file, "w") as f:
        f.write("# Cluster_ID    CHARMM Energy (kcal/mol)    ORCA Energy (kcal/mol)\n")
        for cid, c, o in zip(common_ids, charmm_energies, orca_energies):
            f.write(f"{cid:15s}{c:20.6f}{o:20.6f}\n")

    # ------------------------------------------------------------
    # DataFrame
    # ------------------------------------------------------------
    df = pd.DataFrame({
        "Cluster": common_ids,
        "CHARMM": charmm_energies,
        "ORCA": orca_energies
    })

    # ------------------------------------------------------------
    # Error metrics
    # ------------------------------------------------------------
    df["Error"] = df["CHARMM"] - df["ORCA"]
    df["Abs_Error"] = np.abs(df["Error"])

    r2 = np.corrcoef(df["CHARMM"], df["ORCA"])[0, 1] ** 2
    rmse = np.sqrt(np.mean(df["Error"] ** 2))
    mae = np.mean(df["Abs_Error"])
    max_abs_error = np.max(df["Abs_Error"])

    stats = {
        "r2": r2,
        "rmse": rmse,
        "mae": mae,
        "max_abs_error": max_abs_error,
        "n_points": len(common_ids)
    }

    print(f"\n{label} metrics:")
    print(f"Matched clusters = {len(common_ids)}")
    print(f"R^2              = {r2:.6f}")
    print(f"RMSE             = {rmse:.6f} kcal/mol")
    print(f"MAE              = {mae:.6f} kcal/mol")
    print(f"Max Abs Error    = {max_abs_error:.6f} kcal/mol")
    print(f"Matched data saved to: {output_file}")

    return df, stats


# ============================================================
# Load high and low datasets
# ============================================================
df_high, stats_high = load_dataset(
    high_charmm_file,
    high_orca_file,
    high_output_file,
    label="High"
)

df_low, stats_low = load_dataset(
    low_charmm_file,
    low_orca_file,
    low_output_file,
    label="Low"
)


# ============================================================
# Plot
# ============================================================
fig = plt.figure(figsize=(10, 10))
ax = fig.add_subplot(111)

# High scatter
ax.scatter(
    df_high["ORCA"],
    df_high["CHARMM"],
    color="tab:orange",
    alpha=0.75,
    s=80+100,
    label="High"
)

# Low scatter
ax.scatter(
    df_low["ORCA"],
    df_low["CHARMM"],
    color="blue",
    alpha=0.75,
    s=80+100,
    label="Low"
)

# 1:1 line only
ax.plot(
    [x_min, x_max],
    [y_min, y_max],
    linestyle="--",
    color="black",
    linewidth=3,
    label="1:1 Line"
)

ax.set_xlim(x_min, x_max)
ax.set_ylim(y_min, y_max)
ax.set_aspect("equal", adjustable="box")


n_major_ticks = 4

major_ticks = np.linspace(x_min, x_max, n_major_ticks)

ax.set_xticks(major_ticks)
ax.set_yticks(major_ticks)



ax.set_xlabel(
    r"Ref. $\sum_{i=1}^{190} E^{dimer}_{\mathrm{i}}$ (kcal/mol)",
    fontsize=34
)

ax.set_ylabel(
    r"ML $\sum_{i=1}^{190} E^{dimer}_{\mathrm{i}}$ (kcal/mol)",
    fontsize=34
)

ax.yaxis.tick_right()
ax.yaxis.set_label_position("right")

ax.tick_params(
    axis="both",
    which="major",
    labelsize=38,
    width=5,
    length=15
)

for spine in ax.spines.values():
    spine.set_linewidth(4)


# ============================================================
# Statistics text
# High: top left
# Low : bottom right
# ============================================================
high_text = (
    "High\n"
    f"$R^2$ = {stats_high['r2']:.3f}\n"
    f"RMSE = {stats_high['rmse']:.2f} kcal/mol\n"
    f"MAE = {stats_high['mae']:.2f} kcal/mol\n"
    f"Max Error = {stats_high['max_abs_error']:.2f} kcal/mol"
)

low_text = (
    "Low\n"
    f"$R^2$ = {stats_low['r2']:.3f}\n"
    f"RMSE = {stats_low['rmse']:.2f} kcal/mol\n"
    f"MAE = {stats_low['mae']:.2f} kcal/mol\n"
    f"Max Error = {stats_low['max_abs_error']:.2f} kcal/mol"
)

ax.text(
    0.05,
    0.95,
    high_text,
    transform=ax.transAxes,
    fontsize=24,
    verticalalignment="top",
    horizontalalignment="left"
)

ax.text(
    0.95,
    0.05,
    low_text,
    transform=ax.transAxes,
    fontsize=24,
    verticalalignment="bottom",
    horizontalalignment="right"
)

#ax.legend(
#    fontsize=22,
#    loc="lower left",
#    frameon=True,bbox_to_anchor=(1.02, 0.5),

#)

plt.tight_layout()
plt.savefig(output_figure, dpi=300)
plt.show()

print(f"\nFigure saved to: {output_figure}")
