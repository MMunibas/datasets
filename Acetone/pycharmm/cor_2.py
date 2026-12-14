#!/usr/bin/env python3
"""Compare two ML-PES dimer sums with the same QM cluster formation energies.

Place beside the three input files and run: python plot_two_mlp_pes.py
R2 is squared Pearson correlation, matching co6-mean.py. MAE, maximum absolute
error and RMSE use the original dimer-sum minus QM energies, without fitting.
All three files are matched by Cluster. Only common IDs are compared so the
two sets of statistics use the same reference clusters. No outliers are removed.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator
from matplotlib.lines import Line2D
from matplotlib.offsetbox import AnchoredOffsetbox, DrawingArea, HPacker, TextArea, VPacker

# ============================================================
# INPUT / OUTPUT SETTINGS
# ============================================================
BASE_DIR = Path(__file__).resolve().parent
QM_FILE = BASE_DIR / "formation_energies_kcal_mol.csv"

# Existing distribution: monomers + dimers + trimers in training data.
FILE_123 = BASE_DIR / "review_summed_pycharmm_formation_energy.dat"

# New distribution: monomers + dimers in training data.
FILE_12 = BASE_DIR / "summed_pycharmm_formation_energy.dat"

OUTPUT_PREFIX = BASE_DIR / "correlation_two_mlp_pes"
SHOW_PLOT = True
SAVE_PLOT = True

# ============================================================
# LABELS, COLORS AND MARKERS
# ============================================================
LABEL_123 = "n=123 ML-PES"
LABEL_12 = "n=12 ML-PES"
COLOR_123 = "royalblue"
COLOR_12 = "darkorange"
MARKER_123 = "o"
MARKER_12 = "^"
POINT_SIZE_123 = 65
POINT_SIZE_12 = 75
POINT_ALPHA = 0.75

X_LABEL = r"$E_{\mathrm{cluster}}$ (kcal/mol)"
Y_LABEL = r"$\sum_{i=1}^{190} E_i^{\mathrm{dimer}}$ (kcal/mol)"

# ============================================================
# FIGURE / AXES SETTINGS
# ============================================================
FIGSIZE = (10, 10)
DPI = 300
AXIS_LIMITS = (-95, -55)  # Set to None for automatic common limits.
LABEL_SIZE = 34
TICK_SIZE = 32
STATS_SIZE = 21
AXIS_WIDTH = 3
MAJOR_TICK_WIDTH = 3
MAJOR_TICK_LENGTH = 12
MINOR_TICK_WIDTH = 1.5
MINOR_TICK_LENGTH = 6
N_MAJOR_TICKS = 3
MINOR_SUBDIVISIONS = 6  # Five minor ticks between major ticks.
IDENTITY_WIDTH = 2.5
FIT_WIDTH = 2.8
FIT_STYLE = "-"

STATS_123_POSITION = (0.04, 0.96)  # Top left.
STATS_12_POSITION = (0.96, 0.04)   # Bottom right.
STATS_BACKGROUND_ALPHA = 0.85
STATS_HEADER_MARKER_SIZE = 10
STATS_HEADER_KEY_WIDTH = 32
STATS_HEADER_GAP = 6
STATS_LINE_GAP = 5

# Report outliers, while retaining them in the plot and all statistics.
OUTLIER_FACTOR = 1.30


def validate(frame, column):
    frame["Cluster"] = frame["Cluster"].astype(str).str.strip()
    frame[column] = pd.to_numeric(frame[column], errors="raise")
    if frame["Cluster"].duplicated().any():
        ids = frame.loc[frame["Cluster"].duplicated(False), "Cluster"].tolist()
        raise ValueError(f"Duplicate cluster IDs in {column}: {ids}")
    if not np.isfinite(frame[column].to_numpy(dtype=float)).all():
        raise ValueError(f"Missing or nonfinite energies in {column}")
    return frame


def load_dimer_sum(path, column):
    # Each supplied DAT has one header and two whitespace-separated columns.
    frame = pd.read_csv(path, sep=r"\s+", skiprows=1,
                        names=["Cluster", column])
    return validate(frame, column)


def load_qm(path):
    original = pd.read_csv(path, sep=None, engine="python")
    if original.shape[1] < 2:
        raise ValueError("Cannot separate the columns in the QM file")
    print(f"QM reference column: {original.columns[-1]}")
    frame = original.iloc[:, [0, -1]].copy()
    frame.columns = ["Cluster", "QM_formation_kcalmol"]
    return validate(frame, "QM_formation_kcalmol")


def metrics(reference, values):
    error = values - reference
    absolute_error = np.abs(error)
    r2 = (float(np.corrcoef(reference, values)[0, 1] ** 2)
          if np.ptp(reference) > 0 and np.ptp(values) > 0 else float("nan"))
    return {
        "N": len(reference), "Pearson_R_squared": r2,
        "MAE_kcalmol": float(np.mean(absolute_error)),
        "Max_abs_error_kcalmol": float(np.max(absolute_error)),
        "RMSE_kcalmol": float(np.sqrt(np.mean(error**2))),
    }


def statistics_text(values):
    return (
        f"$R^2$ = {values['Pearson_R_squared']:.3f}\n"
        f"MAE = {values['MAE_kcalmol']:.2f} kcal/mol\n"
        f"Max Error = {values['Max_abs_error_kcalmol']:.2f} kcal/mol\n"
        f"RMSE = {values['RMSE_kcalmol']:.2f} kcal/mol"
    )


def add_statistics_block(ax, label, values, color, marker, position, location):
    """A marker/line key and model label directly above its own statistics."""
    height = STATS_SIZE * 1.3
    key = DrawingArea(STATS_HEADER_KEY_WIDTH, height, 0, 0)
    key.add_artist(Line2D(
        [2, STATS_HEADER_KEY_WIDTH / 2, STATS_HEADER_KEY_WIDTH - 2],
        [height / 2] * 3,
        color=color, linewidth=FIT_WIDTH, linestyle=FIT_STYLE,
        marker=marker, markevery=[1], markersize=STATS_HEADER_MARKER_SIZE,
        markeredgewidth=0, markerfacecolor=color,
    ))
    title = TextArea(label, textprops=dict(color=color, fontsize=STATS_SIZE))
    header = HPacker(children=[key, title], align="center", pad=0,
                     sep=STATS_HEADER_GAP)
    body = TextArea(statistics_text(values),
                    textprops=dict(color=color, fontsize=STATS_SIZE))
    block = VPacker(children=[header, body], align="left", pad=0,
                    sep=STATS_LINE_GAP)
    anchored = AnchoredOffsetbox(
        loc=location, child=block, bbox_to_anchor=position,
        bbox_transform=ax.transAxes, frameon=True, pad=0.3, borderpad=0,
    )
    anchored.patch.set_facecolor("white")
    anchored.patch.set_alpha(STATS_BACKGROUND_ALPHA)
    anchored.patch.set_edgecolor("none")
    anchored.set_zorder(5)
    ax.add_artist(anchored)
    return anchored


def main():
    qm = load_qm(QM_FILE)
    old = load_dimer_sum(FILE_123, "Dimer_sum_123_kcalmol")
    new = load_dimer_sum(FILE_12, "Dimer_sum_12_kcalmol")
    common = set(qm["Cluster"]) & set(old["Cluster"]) & set(new["Cluster"])

    for label, frame in [("QM", qm), (LABEL_123, old), (LABEL_12, new)]:
        excluded = sorted(set(frame["Cluster"]) - common)
        print(f"{label}: {len(frame)} input rows; {len(excluded)} IDs outside the common comparison")
        if excluded:
            print(f"  IDs: {', '.join(excluded)}")
    if len(common) < 2:
        raise ValueError("At least two clusters common to all three files are required")

    data = qm.merge(old, on="Cluster", how="inner", validate="one_to_one")
    data = data.merge(new, on="Cluster", how="inner", validate="one_to_one")
    data["_number"] = data["Cluster"].str.extract(r"(\d+)$", expand=False).astype(int)
    data = data.sort_values("_number").drop(columns="_number").reset_index(drop=True)
    x = data["QM_formation_kcalmol"].to_numpy(dtype=float)
    summaries, outlier_tables = [], []

    distributions = [
        ("123", LABEL_123, "Dimer_sum_123_kcalmol", COLOR_123, MARKER_123, POINT_SIZE_123),
        ("12", LABEL_12, "Dimer_sum_12_kcalmol", COLOR_12, MARKER_12, POINT_SIZE_12),
    ]
    results = {}
    fits = {}
    for tag, label, column, color, marker, size in distributions:
        y = data[column].to_numpy(dtype=float)
        values = metrics(x, y)
        error = y - x
        data[f"Error_{tag}_kcalmol"] = error
        data[f"Abs_error_{tag}_kcalmol"] = np.abs(error)
        worst = int(np.argmax(np.abs(error)))
        values["Max_error_cluster"] = data.loc[worst, "Cluster"]
        if np.ptp(x) > 0:
            slope, intercept = np.polyfit(x, y, 1)
            fits[tag] = (float(slope), float(intercept))
        else:
            fits[tag] = (float("nan"), float("nan"))
            print(f"{label}: fit undefined because all QM energies are identical")
        values["Fit_slope"] = fits[tag][0]
        values["Fit_intercept_kcalmol"] = fits[tag][1]
        results[tag] = values
        summaries.append({"Model": label, **values})
        print(f"\n{label}: N={values['N']}, R2={values['Pearson_R_squared']:.6f}, "
              f"MAE={values['MAE_kcalmol']:.6f}, Max Error={values['Max_abs_error_kcalmol']:.6f}, "
              f"RMSE={values['RMSE_kcalmol']:.6f} kcal/mol")
        print(f"  Maximum-error cluster: {values['Max_error_cluster']}")
        mask = np.abs(error) > OUTLIER_FACTOR * values["MAE_kcalmol"]
        table = pd.DataFrame({"Model": label, "Cluster": data["Cluster"],
                              "QM_kcalmol": x, "Dimer_sum_kcalmol": y,
                              "Error_kcalmol": error, "Abs_error_kcalmol": np.abs(error)})
        outlier_tables.append(table.loc[mask])

    data.to_csv(f"{OUTPUT_PREFIX}_matched.csv", index=False, float_format="%.8f")
    pd.DataFrame(summaries).to_csv(f"{OUTPUT_PREFIX}_statistics.csv", index=False)
    pd.concat(outlier_tables, ignore_index=True).to_csv(f"{OUTPUT_PREFIX}_outliers.csv", index=False)

    if AXIS_LIMITS is None:
        combined = np.concatenate([x, data[distributions[0][2]].to_numpy(),
                                    data[distributions[1][2]].to_numpy()])
        low, high = combined.min(), combined.max()
        padding = 0.06 * max(high - low, 1.0)
        limits = (low - padding, high + padding)
    else:
        limits = AXIS_LIMITS

    fig, ax = plt.subplots(figsize=FIGSIZE)
    x_fit = np.linspace(limits[0], limits[1], 200)
    for tag, label, column, color, marker, size in distributions:
        ax.scatter(x, data[column], color=color, marker=marker, s=size,
                   alpha=POINT_ALPHA, edgecolors="none", label=label, zorder=3)
        slope, intercept = fits[tag]
        if np.isfinite([slope, intercept]).all():
            ax.plot(x_fit, slope * x_fit + intercept, color=color,
                    linewidth=FIT_WIDTH, linestyle=FIT_STYLE, zorder=2)
    # Keep the dashed 1:1 reference; the model keys live in the stats blocks.
    ax.plot(limits, limits, "k--", linewidth=IDENTITY_WIDTH, zorder=1)
    ax.set_xlim(limits)
    ax.set_ylim(limits)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel(X_LABEL, fontsize=LABEL_SIZE)
    ax.set_ylabel(Y_LABEL, fontsize=LABEL_SIZE)
    ticks = np.linspace(*limits, N_MAJOR_TICKS)
    ax.set_xticks(ticks)
    ax.set_yticks(ticks)
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_minor_locator(AutoMinorLocator(MINOR_SUBDIVISIONS))
    ax.tick_params(which="major", labelsize=TICK_SIZE, width=MAJOR_TICK_WIDTH, length=MAJOR_TICK_LENGTH)
    ax.tick_params(which="minor", width=MINOR_TICK_WIDTH, length=MINOR_TICK_LENGTH)
    for spine in ax.spines.values():
        spine.set_linewidth(AXIS_WIDTH)
    add_statistics_block(ax, LABEL_123, results["123"], COLOR_123, MARKER_123,
                         STATS_123_POSITION, "upper left")
    add_statistics_block(ax, LABEL_12, results["12"], COLOR_12, MARKER_12,
                         STATS_12_POSITION, "lower right")
    fig.tight_layout()
    if SAVE_PLOT:
        for extension in ("png", "pdf"):
            filename = f"{OUTPUT_PREFIX}.{extension}"
            fig.savefig(filename, dpi=DPI, bbox_inches="tight")
            print(f"Saved: {filename}")
    if SHOW_PLOT:
        plt.show()
    else:
        plt.close(fig)


if __name__ == "__main__":
    main()

