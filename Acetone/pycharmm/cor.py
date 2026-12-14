#!/usr/bin/env python3

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator


# ============================================================
# FILE SETTINGS
# ============================================================
BASE_DIR = Path(__file__).resolve().parent

DIMER_FILE = BASE_DIR / "review_summed_pycharmm_formation_energy.dat"
QM_FILE = BASE_DIR / "formation_energies_kcal_mol.csv"

MATCHED_FILE = BASE_DIR / "cor.dat"
OUTLIER_FILE = BASE_DIR / "outliers.dat"
STATISTICS_FILE = BASE_DIR / "correlation_statistics.csv"

FIGURE_PREFIX = BASE_DIR / "correlation_plot_with_fit"

SHOW_PLOT = True
SAVE_PLOT = True


# ============================================================
# PLOT SETTINGS
# ============================================================
FIGSIZE = (10, 10)
DPI = 300

POINT_COLOR = "blue"
POINT_SIZE = 60
POINT_ALPHA = 0.7

FIT_COLOR = "green"
FIT_WIDTH = 4

IDENTITY_COLOR = "black"
IDENTITY_WIDTH = 3

LABEL_SIZE = 34
TICK_SIZE = 32
STATS_SIZE = 24
LEGEND_SIZE = 18

AXIS_WIDTH = 3
MAJOR_TICK_WIDTH = 3
MAJOR_TICK_LENGTH = 12
MINOR_TICK_WIDTH = 1.5
MINOR_TICK_LENGTH = 6

N_MAJOR_TICKS = 3
MINOR_SUBDIVISIONS = 6  # Five minor ticks between major ticks

# Use the same limits on both axes.
# Set to None for automatic limits.
AXIS_LIMITS = (-95, -55)

X_LABEL = r"$E_{\mathrm{cluster}}$ (kcal/mol)"
Y_LABEL = (
    r"$\sum_{i=1}^{190} E_i^{\mathrm{dimer}}$"
    " (kcal/mol)"
)

STATS_POSITION = (0.05, 0.95)
LEGEND_LOCATION = "lower right"

# Outliers are reported but remain included in the plot and statistics.
OUTLIER_FACTOR = 1.30


# ============================================================
# FUNCTIONS
# ============================================================
def cluster_number(cluster_id):
    return int(cluster_id.rsplit("_", 1)[-1])


def validate_data(frame, energy_column):
    frame["Cluster"] = frame["Cluster"].astype(str).str.strip()

    frame[energy_column] = pd.to_numeric(
        frame[energy_column],
        errors="raise",
    )

    if frame["Cluster"].duplicated().any():
        duplicate_ids = frame.loc[
            frame["Cluster"].duplicated(False),
            "Cluster",
        ].tolist()

        raise ValueError(f"Duplicate cluster IDs: {duplicate_ids}")

    values = frame[energy_column].to_numpy(dtype=float)

    if not np.isfinite(values).all():
        raise ValueError(
            f"Nonfinite energies found in column: {energy_column}"
        )

    return frame


def main():
    # --------------------------------------------------------
    # Read summed dimer energies.
    # The file has ONE header line.
    # Both input energy columns are already in kcal/mol.
    # --------------------------------------------------------
    dimers = pd.read_csv(
        DIMER_FILE,
        sep=r"\s+",
        skiprows=1,
        names=["Cluster", "Dimer_sum"],
    )

    # --------------------------------------------------------
    # Read QM cluster energies.
    # First column: cluster ID.
    # Last column: formation energy in kcal/mol.
    # Automatically detect comma/tab delimiters.
    # --------------------------------------------------------
    qm_input = pd.read_csv(
        QM_FILE,
        sep=None,
        engine="python",
    )

    if qm_input.shape[1] < 2:
        raise ValueError("Could not separate the QM file columns.")

    print(f"Using QM energy column: {qm_input.columns[-1]}")

    qm = qm_input.iloc[:, [0, -1]].copy()
    qm.columns = ["Cluster", "QM_formation"]

    dimers = validate_data(dimers, "Dimer_sum")
    qm = validate_data(qm, "QM_formation")

    # --------------------------------------------------------
    # Match by cluster ID, not row order.
    # --------------------------------------------------------
    missing_dimer = sorted(
        set(qm["Cluster"]) - set(dimers["Cluster"])
    )
    missing_qm = sorted(
        set(dimers["Cluster"]) - set(qm["Cluster"])
    )

    print(f"QM clusters without dimer sums: {missing_dimer}")
    print(f"Dimer-sum clusters without QM data: {missing_qm}")

    data = qm.merge(
        dimers,
        on="Cluster",
        how="inner",
        validate="one_to_one",
    )

    if len(data) < 2:
        raise ValueError("At least two matched clusters are required.")

    data["_number"] = data["Cluster"].map(cluster_number)

    data = (
        data.sort_values("_number")
        .drop(columns="_number")
        .reset_index(drop=True)
    )

    x = data["QM_formation"].to_numpy(dtype=float)
    y = data["Dimer_sum"].to_numpy(dtype=float)

    if np.ptp(x) == 0:
        raise ValueError(
            "All QM energies are identical; a linear fit is undefined."
        )

    # --------------------------------------------------------
    # Error metrics from the original energies.
    # R² = squared Pearson correlation, as in co6-mean.py.
    # --------------------------------------------------------
    error = y - x
    absolute_error = np.abs(error)

    r2 = (
        float(np.corrcoef(x, y)[0, 1] ** 2)
        if np.ptp(y) > 0
        else float("nan")
    )

    mae = float(np.mean(absolute_error))
    rmse = float(np.sqrt(np.mean(error**2)))
    max_abs_error = float(np.max(absolute_error))

    worst_index = int(np.argmax(absolute_error))
    worst_cluster = data.loc[worst_index, "Cluster"]

    data["Error"] = error
    data["Abs_Error"] = absolute_error

    # --------------------------------------------------------
    # Linear fit: dimer sum = slope * QM energy + intercept.
    # --------------------------------------------------------
    slope, intercept = np.polyfit(x, y, 1)

    print("\nLinear fit:")
    print(f"Dimer sum = {slope:.6f} * QM energy {intercept:+.6f}")

    print("\nStatistics:")
    print(f"Matched clusters = {len(data)}")
    print(f"R²               = {r2:.6f}")
    print(f"MAE              = {mae:.6f} kcal/mol")
    print(f"Max Abs Error    = {max_abs_error:.6f} kcal/mol")
    print(f"RMSE             = {rmse:.6f} kcal/mol")
    print(f"Max-error cluster: {worst_cluster}")

    # --------------------------------------------------------
    # Save matched energies and errors.
    # --------------------------------------------------------
    with MATCHED_FILE.open("w") as handle:
        handle.write(
            "# Cluster_ID  Dimer_sum(kcal/mol)  "
            "QM_formation(kcal/mol)  Error  Abs_Error\n"
        )

        for _, row in data.iterrows():
            handle.write(
                f"{row['Cluster']:15s}"
                f"{row['Dimer_sum']:20.6f}"
                f"{row['QM_formation']:20.6f}"
                f"{row['Error']:20.6f}"
                f"{row['Abs_Error']:20.6f}\n"
            )

    pd.DataFrame([{
        "N": len(data),
        "Pearson_R_squared": r2,
        "MAE_kcalmol": mae,
        "Max_abs_error_kcalmol": max_abs_error,
        "RMSE_kcalmol": rmse,
        "Max_error_cluster": worst_cluster,
        "Slope": slope,
        "Intercept_kcalmol": intercept,
    }]).to_csv(STATISTICS_FILE, index=False)

    # --------------------------------------------------------
    # Identify outliers without excluding them.
    # --------------------------------------------------------
    outlier_cutoff = OUTLIER_FACTOR * mae

    outliers = data.loc[
        data["Abs_Error"] > outlier_cutoff
    ].copy()

    outliers = outliers.sort_values(
        "Abs_Error",
        ascending=False,
    )

    print(
        f"\nOutlier criterion: Abs_Error > "
        f"{OUTLIER_FACTOR:.2f} × MAE "
        f"= {outlier_cutoff:.6f} kcal/mol"
    )

    if outliers.empty:
        print("No outliers found.")
    else:
        print(outliers.to_string(index=False))

    with OUTLIER_FILE.open("w") as handle:
        handle.write(
            f"# Outlier criterion: Abs_Error > "
            f"{OUTLIER_FACTOR:.2f} * MAE\n"
        )
        handle.write(f"# Cutoff = {outlier_cutoff:.6f} kcal/mol\n")
        handle.write(
            "# Cluster_ID  QM_formation(kcal/mol)  "
            "Dimer_sum(kcal/mol)  Error  Abs_Error\n"
        )

        for _, row in outliers.iterrows():
            handle.write(
                f"{row['Cluster']:15s}"
                f"{row['QM_formation']:20.6f}"
                f"{row['Dimer_sum']:20.6f}"
                f"{row['Error']:20.6f}"
                f"{row['Abs_Error']:20.6f}\n"
            )

    # --------------------------------------------------------
    # Axis limits.
    # --------------------------------------------------------
    if AXIS_LIMITS is None:
        lower = min(x.min(), y.min())
        upper = max(x.max(), y.max())

        padding = 0.06 * max(upper - lower, 1.0)
        limits = (lower - padding, upper + padding)
    else:
        limits = AXIS_LIMITS

    x_fit = np.linspace(limits[0], limits[1], 200)
    y_fit = slope * x_fit + intercept

    # --------------------------------------------------------
    # Plot: no cluster-ID annotations.
    # --------------------------------------------------------
    fig, ax = plt.subplots(figsize=FIGSIZE)

    ax.scatter(
        x,
        y,
        color=POINT_COLOR,
        s=POINT_SIZE,
        alpha=POINT_ALPHA,
        edgecolors="none",
        label="Cluster energies",
        zorder=3,
    )

    ax.plot(
        limits,
        limits,
        linestyle="--",
        color=IDENTITY_COLOR,
        linewidth=IDENTITY_WIDTH,
        label="1:1 line",
        zorder=1,
    )

    ax.plot(
        x_fit,
        y_fit,
        color=FIT_COLOR,
        linewidth=FIT_WIDTH,
        label=f"Fit: y = {slope:.2f}x {intercept:+.2f}",
        zorder=2,
    )

    ax.set_xlim(limits)
    ax.set_ylim(limits)
    ax.set_aspect("equal", adjustable="box")

    ax.set_xlabel(X_LABEL, fontsize=LABEL_SIZE)
    ax.set_ylabel(Y_LABEL, fontsize=LABEL_SIZE)

    ticks = np.linspace(
        limits[0],
        limits[1],
        N_MAJOR_TICKS,
    )

    ax.set_xticks(ticks)
    ax.set_yticks(ticks)

    ax.xaxis.set_minor_locator(
        AutoMinorLocator(MINOR_SUBDIVISIONS)
    )
    ax.yaxis.set_minor_locator(
        AutoMinorLocator(MINOR_SUBDIVISIONS)
    )

    ax.tick_params(
        axis="both",
        which="major",
        labelsize=TICK_SIZE,
        width=MAJOR_TICK_WIDTH,
        length=MAJOR_TICK_LENGTH,
    )

    ax.tick_params(
        axis="both",
        which="minor",
        width=MINOR_TICK_WIDTH,
        length=MINOR_TICK_LENGTH,
    )

    for spine in ax.spines.values():
        spine.set_linewidth(AXIS_WIDTH)

    metrics_text = (
        f"$R^2$ = {r2:.3f}\n"
        f"MAE = {mae:.2f} kcal/mol\n"
        f"Max Error = {max_abs_error:.2f} kcal/mol\n"
        f"RMSE = {rmse:.2f} kcal/mol"
    )

    ax.text(
        *STATS_POSITION,
        metrics_text,
        transform=ax.transAxes,
        fontsize=STATS_SIZE,
        verticalalignment="top",
    )

    ax.legend(
        fontsize=LEGEND_SIZE,
        loc=LEGEND_LOCATION,
        frameon=False,
    )

    fig.tight_layout()

    if SAVE_PLOT:
        for extension in ("png", "pdf"):
            filename = f"{FIGURE_PREFIX}.{extension}"

            fig.savefig(
                filename,
                dpi=DPI,
                bbox_inches="tight",
            )

            print(f"Saved figure: {filename}")

    if SHOW_PLOT:
        plt.show()
    else:
        plt.close(fig)

    print(f"\nMatched data: {MATCHED_FILE}")
    print(f"Statistics:   {STATISTICS_FILE}")
    print(f"Outliers:     {OUTLIER_FILE}")


if __name__ == "__main__":
    main()
