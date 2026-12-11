import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# ============================================================
# File paths
# ============================================================
charmm_file = "review_summed_pycharmm_formation_energy.dat" #"dim_sums-formation.dat"
orca_file = "dim_sums-formation.dat" #"formation_energies_kcal_mol.csv"
output_file = "cor.dat"
outlier_file = "outliers.dat"

HARTREE_TO_KCAL = 627.509

# ============================================================
# Load CHARMM dimer-sum formation energies
# File format:
# Cluster Formation Energy Sums (in Hartree)
# ------------------------------------------
# 100_lig_1    -0.12345678
# ============================================================
charmm_data = np.loadtxt(charmm_file, skiprows=2, dtype=str)

charmm_dict = {
    row[0]: float(row[1]) #* HARTREE_TO_KCAL
    for row in charmm_data
}

# ============================================================
# Load ORCA cluster interaction / formation energies
# Expected column:
# row[0] = cluster ID
# row[4] = ORCA energy in kcal/mol
# ============================================================
orca_data = np.loadtxt(orca_file, skiprows=2, dtype=str)

orca_dict = {
    row[0]: float(row[1]) * HARTREE_TO_KCAL 
    for row in orca_data
}

# ============================================================
# Match cluster IDs
# ============================================================
common_ids = sorted(set(charmm_dict.keys()) & set(orca_dict.keys()))

if len(common_ids) == 0:
    raise ValueError("No matching cluster IDs found between CHARMM and ORCA files.")

charmm_energies = np.array([charmm_dict[cid] for cid in common_ids])
orca_energies = np.array([orca_dict[cid] for cid in common_ids])

# ============================================================
# Save matched data
# ============================================================
with open(output_file, "w") as f:
    f.write("# Cluster_ID    CHARMM Energy (kcal/mol)    ORCA Energy (kcal/mol)\n")
    for cid, c, o in zip(common_ids, charmm_energies, orca_energies):
        f.write(f"{cid:15s}{c:20.6f}{o:20.6f}\n")

# ============================================================
# DataFrame
# ============================================================
df = pd.DataFrame({
    "Cluster": common_ids,
    "CHARMM": charmm_energies,
    "ORCA": orca_energies
})

# ============================================================
# Error metrics
# ============================================================
df["Error"] = df["CHARMM"] - df["ORCA"]
df["Abs_Error"] = np.abs(df["Error"])

r2 = np.corrcoef(df["CHARMM"], df["ORCA"])[0, 1] ** 2
rmse = np.sqrt(np.mean(df["Error"] ** 2))
mae = np.mean(df["Abs_Error"])
max_abs_error = np.max(df["Abs_Error"])

# ============================================================
# Outlier detection
# Criterion: Abs_Error > 1.30 * MAE
# ============================================================
outlier_factor = 1.30
outlier_cutoff = outlier_factor * mae

outliers = df[df["Abs_Error"] > outlier_cutoff].copy()

print("\nOutlier criterion:")
print(f"Abs_Error > {outlier_factor:.2f} * MAE = {outlier_cutoff:.6f} kcal/mol")

print("\nOutliers:")
if len(outliers) == 0:
    print("No outliers found.")
else:
    print(
        outliers[
            ["Cluster", "ORCA", "CHARMM", "Error", "Abs_Error"]
        ].to_string(index=False)
    )

# Save outliers
with open(outlier_file, "w") as f:
    f.write(f"# Outlier criterion: Abs_Error > {outlier_factor:.2f} * MAE\n")
    f.write(f"# MAE = {mae:.6f} kcal/mol\n")
    f.write(f"# Cutoff = {outlier_cutoff:.6f} kcal/mol\n")
    f.write("# Cluster    ORCA(kcal/mol)    CHARMM(kcal/mol)    Error(CHARMM-ORCA)    Abs_Error\n")

    for _, row in outliers.iterrows():
        f.write(
            f"{row['Cluster']:15s}"
            f"{row['ORCA']:20.6f}"
            f"{row['CHARMM']:20.6f}"
            f"{row['Error']:20.6f}"
            f"{row['Abs_Error']:20.6f}\n"
        )

# ============================================================
# Linear regression
# CHARMM = slope * ORCA + intercept
# ============================================================
slope, intercept = np.polyfit(df["ORCA"], df["CHARMM"], 1)

print("\nFit line:")
print(f"CHARMM = {slope:.6f} * ORCA + {intercept:.6f}")

print("\nMetrics:")
print(f"R^2           = {r2:.6f}")
print(f"RMSE          = {rmse:.6f} kcal/mol")
print(f"MAE           = {mae:.6f} kcal/mol")
print(f"Max Abs Error = {max_abs_error:.6f} kcal/mol")

# ============================================================
# Plot: first figure only
# ============================================================
x_min, x_max = -95, -55
y_min, y_max = -95, -55

x_fit = np.linspace(x_min, x_max, 200)
y_fit = slope * x_fit + intercept

fig = plt.figure(figsize=(10, 10))
ax = fig.add_subplot(111)

# Scatter points
ax.scatter(
    df["ORCA"],
    df["CHARMM"],
    color="blue",
    alpha=0.7,
    label="Cluster Energies"
)

# 1:1 line
ax.plot(
    [x_min, x_max],
    [y_min, y_max],
    linestyle="--",
    color="black",
    linewidth=3,
    label="1:1 Line"
)

# Fit line
ax.plot(
    x_fit,
    y_fit,
    color="green",
    linewidth=4,
    label=f"Fit: y = {slope:.2f}x + {intercept:.2f}"
)

ax.set_xlim(x_min, x_max)
ax.set_ylim(y_min, y_max)
ax.set_aspect("equal", adjustable="box")

#ax.set_xlabel(r"$E^{inter}$ (kcal/mol)", fontsize=34)
ax.set_ylabel(
    r"$\sum_{i=1}^{190} E^{dimer}_{\mathrm{i}}$ (kcal/mol)",
    fontsize=34
)
ax.set_xlabel(
    r"$\sum_{i=1}^{190} E^{dimer}_{\mathrm{i}}$ (kcal/mol)",
    fontsize=34
)


ax.tick_params(
    axis="both",
    which="major",
    labelsize=38,
    width=5,
    length=15
)

metrics_text = (
    f"$R^2$ = {r2:.3f}\n"
    f"RMSE = {rmse:.2f} kcal/mol\n"
    f"MAE = {mae:.2f} kcal/mol\n"
    f"Max Error = {max_abs_error:.2f} kcal/mol\n"
    f"Slope = {slope:.2f}"
)

ax.text(
    0.05,
    0.95,
    metrics_text,
    transform=ax.transAxes,
    fontsize=24,
    verticalalignment="top"
)

ax.legend(
    fontsize=20,
    loc="lower right",
    frameon=False
)

plt.tight_layout()
plt.savefig("correlation_plot_with_fit.png", dpi=300)
plt.show()

print(f"\nMatched data saved to: {output_file}")
print(f"Outliers saved to: {outlier_file}")
print("Figure saved to: correlation_plot_with_fit.png")
