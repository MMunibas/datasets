#!/usr/bin/env python3
"""Portable Digital Discovery figure, adapted from markus_dd_2.py.
Panel A: HF + pair-correlation versus direct MP2 interaction energy.
Panel B: ab initio and two ML-PES dimer sums versus n=20 interactions.
Defaults read copied original tables beside this script. --reextracted selects
the regenerated LHS tables under reextracted/. No source-tree paths are used.
R² is squared Pearson correlation; errors are measured from y=x.
"""
import argparse
import csv
import sys
import matplotlib
if "--no-show" in sys.argv:
    matplotlib.use("Agg")
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator, StrMethodFormatter

# ------------------------ USER SETTINGS ------------------------
SOTIRIS_LIMITS = (-95, 5)  # Panel A: x and y, kcal/mol.
SOTIRIS_MAJOR_TICKS = (-95, -70, -45, -20, 5)
COMPARISON_LIMITS = (-95, -65)  # Panel B: x and y, kcal/mol.

BASE_DIR = Path(__file__).resolve().parent
QM_FILE = BASE_DIR / 'formation_energies_kcal_mol.csv'
AB_INITIO_FILE = BASE_DIR / 'acetone-dimer_cluster_sums.dat'
TWO_BODY_FILE = BASE_DIR / 'summed_pycharmm_formation_energy.dat'
THREE_BODY_FILE = BASE_DIR / 'review_summed_pycharmm_formation_energy.dat'
AB_INITIO_UNIT = 'hartree'  # The supplied ab initio DAT is in Hartree.
HARTREE_TO_KCAL = 627.509474
OUTPUT_PREFIX = BASE_DIR / 'figures/dd_final'
SHOW_PLOT = True
SAVE_PLOT = True
FIGSIZE = (28, 14)
DPI = 300
LABEL_SIZE = 40
TICK_SIZE = 40
DRAW_FIT_A = False
DRAW_FIT_B = True
PANEL_A_LEGEND_SIZE = 28
PANEL_A_LEGEND_SPLIT = 8
PANEL_A_LEGEND_LABEL_SPACING = 0.30
PANEL_A_UPPER_LEGEND_LOCATION = 'upper left'
PANEL_A_LOWER_LEGEND_LOCATION = 'lower right'
MODEL_LEGEND_SIZE = 32
AXIS_WIDTH = 4
FIT_WIDTH = 3.8
PANEL_A_FIT_COLOR = '#555555'
IDENTITY_WIDTH = 4.5
POINT_ALPHA = 0.75
N_MAJOR_TICKS = 4
MINOR_SUBDIVISIONS = 6
OUTLIER_FACTOR = 1.30
# tag, displayed label, column, color, marker, scatter area
DISTRIBUTIONS = [
    ('abinitio', 'Ab initio', 'Ab_initio_dimer_sum_kcalmol', 'blue', 'o', 200),
    ('12', r'$n=[12]$ ML-PES', 'Dimer_sum_12_kcalmol', 'red', '^', 200),
    ('123', r'$n=[123]$ ML-PES', 'Dimer_sum_123_kcalmol', 'green', 's', 200),
]
SOTIRIS = 'sotiris_interaction_kcal_mol'
DIRECT = 'direct_dlpno_interaction_kcal_mol'
DIMER = 'dimer_sum_interaction_kcal_mol'
LABELS = {
    SOTIRIS: r'$\left[\Delta E_{\mathrm{HF}}^{(n)} + \Delta E_{\mathrm{corr}}^{1+2}\right]$',
    DIRECT: r'$\Delta E_{\mathrm{DLPNO-MP2}}^{(n)}$',
    DIMER: r'$\sum_{i<j}\Delta E_{ij}^{\mathrm{DLPNO-MP2}}$',
}
UNIT = '(kcal/mol)'
X_LABEL = LABELS[DIRECT] + ' ' + UNIT
Y_LABEL = r'$\sum_{i=1}^{190}\Delta E_i^{\mathrm{dimer}}$' + ' ' + UNIT
# ---------------------------------------------------------------


def validate(frame, column):
    if frame.empty:
        raise ValueError(f'No data in {column}')
    if frame['Cluster'].isna().any():
        raise ValueError(f'Missing cluster ID in {column}')
    frame['Cluster'] = frame['Cluster'].astype(str).str.strip()
    if (frame['Cluster'] == '').any() or frame['Cluster'].duplicated().any():
        raise ValueError(f'Empty or duplicate cluster IDs in {column}')
    frame[column] = pd.to_numeric(frame[column], errors='raise')
    if not np.isfinite(frame[column].to_numpy(dtype=float)).all():
        raise ValueError(f'Missing or nonfinite energies in {column}')
    return frame


def load_dimer_sum(path, column, factor=1.0):
    """Accept the supplied one-header ML DAT and two-header ab initio DAT."""
    rows = []
    with Path(path).open() as f:
        for lineno, line in enumerate(f, 1):
            text = line.strip()
            if not text or text.startswith(('#', 'Cluster', 'Dimer', '---')):
                continue
            fields = text.split()
            if len(fields) != 2:
                raise ValueError(f'{path}, line {lineno}: expected ID and energy')
            try:
                energy = float(fields[1].replace('D', 'E').replace('d', 'e')) * factor
            except ValueError as exc:
                raise ValueError(f'{path}, line {lineno}: invalid energy') from exc
            rows.append((fields[0], energy))
    return validate(pd.DataFrame(rows, columns=['Cluster', column]), column)


def load_qm(path):
    original = pd.read_csv(path, sep=None, engine='python')
    if original.shape[1] < 2:
        raise ValueError(f'{path}: cannot separate QM columns')
    print(f'QM reference: {Path(path).resolve()} [last column: {original.columns[-1]}]')
    frame = original.iloc[:, [0, -1]].copy()
    frame.columns = ['Cluster', 'QM_formation_kcalmol']
    return validate(frame, 'QM_formation_kcalmol')


def load_comparison(qm_path, ab_path, two_path, three_path):
    if AB_INITIO_UNIT not in ('hartree', 'kcal/mol'):
        raise ValueError('AB_INITIO_UNIT must be hartree or kcal/mol')
    factor = HARTREE_TO_KCAL if AB_INITIO_UNIT == 'hartree' else 1.0
    frames = [
        ('QM', load_qm(qm_path)),
        ('Ab initio', load_dimer_sum(ab_path, DISTRIBUTIONS[0][2], factor)),
        ('n=12 ML-PES', load_dimer_sum(two_path, DISTRIBUTIONS[1][2])),
        ('n=123 ML-PES', load_dimer_sum(three_path, DISTRIBUTIONS[2][2])),
    ]
    print(f'Ab initio sums: {Path(ab_path).resolve()} [{AB_INITIO_UNIT}; multiplier {factor}]')
    print(f'Two-body PES sums: {Path(two_path).resolve()} [kcal/mol]')
    print(f'Trimer-trained PES sums: {Path(three_path).resolve()} [kcal/mol]')
    common = set.intersection(*(set(frame['Cluster']) for _, frame in frames))
    for label, frame in frames:
        print(f'{label}: {len(frame)} rows, {len(set(frame.Cluster)-common)} outside common IDs')
    if len(common) < 2:
        raise ValueError('At least two cluster IDs common to all FOUR tables are required')
    data = frames[0][1]
    for _, frame in frames[1:]:
        data = data.merge(frame, on='Cluster', how='inner', validate='one_to_one')
    return data.sort_values('Cluster', key=lambda s: s.str.extract(r'(\d+)$', expand=False).astype(int)).reset_index(drop=True)


def metrics(x, y):
    error = y-x
    varying = len(x) >= 2 and np.ptp(x) > 0
    r2 = float(np.corrcoef(x, y)[0, 1]**2) if varying and np.ptp(y) > 0 else float('nan')
    slope, intercept = np.polyfit(x, y, 1) if varying else (float('nan'), float('nan'))
    return dict(N=len(x), Pearson_R_squared=r2, MAE_kcalmol=float(np.mean(np.abs(error))),
                Max_abs_error_kcalmol=float(np.max(np.abs(error))), RMSE_kcalmol=float(np.sqrt(np.mean(error**2))),
                Fit_slope=float(slope), Fit_intercept_kcalmol=float(intercept))


def axis_style(ax, limits, xlabel, ylabel):
    ax.set(xlim=limits, ylim=limits, xlabel=xlabel, ylabel=ylabel)
    ax.set_aspect('equal', adjustable='box')
    ax.xaxis.label.set_size(LABEL_SIZE)
    ax.yaxis.label.set_size(LABEL_SIZE)
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_ticks(np.linspace(*limits, N_MAJOR_TICKS))
        axis.set_minor_locator(AutoMinorLocator(MINOR_SUBDIVISIONS))
    ax.tick_params(which='major', labelsize=TICK_SIZE, width=7, length=12)
    ax.tick_params(which='minor', width=6.5, length=8)
    for spine in ax.spines.values():
        spine.set_linewidth(AXIS_WIDTH)


def choose_limits(values, configured):
    if configured is not None:
        limits = tuple(configured)
        if len(limits) != 2 or not np.isfinite(limits).all() or limits[0] >= limits[1]:
            raise ValueError('LIMITS must be None or an increasing finite pair')
        return limits
    low, high = np.min(values), np.max(values)
    pad = 0.06*max(high-low, 1.0)
    return low-pad, high+pad


def draw_comparison(ax, data, limits_config=COMPARISON_LIMITS):
    data = data.copy()
    x = data['QM_formation_kcalmol'].to_numpy(float)
    limits = choose_limits(np.concatenate([x]+[data[d[2]].to_numpy(float) for d in DISTRIBUTIONS]), limits_config)
    stats, outliers = [], []
    for tag, label, column, color, marker, size in DISTRIBUTIONS:
        y = data[column].to_numpy(float)
        result = metrics(x, y)
        result.update(Model=label, Color=color, Max_error_cluster=data.loc[int(np.argmax(np.abs(y-x))), 'Cluster'])
        stats.append(result)
        data[f'Error_{tag}_kcalmol'] = y-x
        data[f'Abs_error_{tag}_kcalmol'] = np.abs(y-x)
        ax.scatter(x, y, s=size, c=color, marker=marker, alpha=POINT_ALPHA, edgecolors='none', label=label, zorder=3)
        if DRAW_FIT_B and np.isfinite(result['Fit_slope']):
            xx = np.linspace(x.min(), x.max(), 200)
            ax.plot(xx, result['Fit_slope']*xx+result['Fit_intercept_kcalmol'], color=color, lw=FIT_WIDTH, zorder=2)
        table = pd.DataFrame(dict(Model=label, Cluster=data.Cluster, QM_kcalmol=x, Dimer_sum_kcalmol=y,
                                  Error_kcalmol=y-x, Abs_error_kcalmol=np.abs(y-x)))
        outliers.append(table.loc[np.abs(y-x) > OUTLIER_FACTOR*result['MAE_kcalmol']])
        print(f"{label} ({color}): N={result['N']}, R2={result['Pearson_R_squared']:.6f}, "
              f"MAE={result['MAE_kcalmol']:.6f}, Max Error={result['Max_abs_error_kcalmol']:.6f}, RMSE={result['RMSE_kcalmol']:.6f} kcal/mol")
    ax.plot(limits, limits, 'k--', lw=IDENTITY_WIDTH, zorder=1)
    axis_style(ax, limits, X_LABEL, Y_LABEL)
    ax.legend(loc='upper left', fontsize=MODEL_LEGEND_SIZE, frameon=False)
    return data, pd.DataFrame(stats), pd.concat(outliers, ignore_index=True)


def save_comparison_tables(prefix, matched, stats, outliers):
    prefix.parent.mkdir(parents=True, exist_ok=True)
    matched.to_csv(f'{prefix}_matched.csv', index=False, float_format='%.8f')
    stats.to_csv(f'{prefix}_statistics.csv', index=False)
    outliers.to_csv(f'{prefix}_outliers.csv', index=False)


def add_input_arguments(p):
    p.add_argument('--qm', type=Path, default=QM_FILE)
    p.add_argument('--ab-initio', type=Path, default=AB_INITIO_FILE)
    p.add_argument('--two-body', type=Path, default=TWO_BODY_FILE)
    p.add_argument('--three-body', type=Path, default=THREE_BODY_FILE)
    p.add_argument('--no-show', action='store_true')



def read_data(path):
    rows=[];seen=set()
    with path.open(newline='') as f:
        reader=csv.DictReader(f,delimiter='\t')
        required={'n','sample',SOTIRIS,DIRECT,DIMER}
        if not required<=set(reader.fieldnames or []):
            raise ValueError('DAT header does not match the extraction script')
        for lineno,r in enumerate(reader,2):
            try:
                row={'n':int(r['n']),'sample':r['sample']}
                for key in [SOTIRIS,DIRECT,DIMER]:
                    row[key]=float(r[key])
                if not all(np.isfinite(row[k]) for k in [SOTIRIS,DIRECT,DIMER]):
                    raise ValueError('nonfinite energy')
                identity=(row['n'],row['sample'])
                if identity in seen:
                    raise ValueError('duplicate sample')
                seen.add(identity);rows.append(row)
            except (ValueError,TypeError) as exc:
                raise ValueError(f'DAT line {lineno}: {exc}') from exc
    if not rows:
        raise ValueError('No complete extracted samples')
    return rows

def read_n20_data(path):
    """Convert the PASS-only n20 summary to the same columns as the DAT."""
    mapping = {
        SOTIRIS: 'Sotiris_formation_kcalmol',
        DIRECT: 'Full_formation_kcalmol',
        DIMER: 'Dimer_formation_sum_kcalmol',
    }
    rows = []
    seen = set()
    with path.open(newline='') as f:
        reader = csv.DictReader(f)
        required = {'Cluster', 'N', 'N_pairs', 'Geometry_check', *mapping.values()}
        if not required <= set(reader.fieldnames or []):
            raise ValueError(f'{path}: missing n20 summary columns: {sorted(required-set(reader.fieldnames or []))}')
        for lineno, r in enumerate(reader, 2):
            try:
                if int(r['N']) != 20 or int(r['N_pairs']) != 190:
                    raise ValueError('expected N=20 and N_pairs=190')
                if r['Geometry_check'].strip() != 'PASS':
                    raise ValueError('geometry check is not PASS')
                cluster = r['Cluster'].strip()
                if not cluster or cluster in seen:
                    raise ValueError('empty or duplicate cluster ID')
                row = {'n': 20, 'sample': cluster}
                for key, column in mapping.items():
                    row[key] = float(r[column])
                    if not np.isfinite(row[key]):
                        raise ValueError(f'nonfinite {column}')
                seen.add(cluster)
                rows.append(row)
            except (ValueError, TypeError) as exc:
                raise ValueError(f'{path}, line {lineno}: {exc}') from exc
    if not rows:
        raise ValueError(f'{path}: no complete n=20 clusters')
    return rows

def locate_input(explicit, candidates, label):
    if explicit is not None:
        path = explicit.expanduser().resolve()
        if not path.is_file():
            raise ValueError(f'{label} not found: {path}')
        return path
    for path in candidates:
        if path.is_file():
            return path.resolve()
    raise ValueError(f'{label} not found. Checked: '+', '.join(str(p) for p in candidates))

def select_range(rows,first,last):
    if not 3<=first<=last<=20:
        raise ValueError('Require 3 <= FIRST_N <= LAST_N <= 20')
    selected=[r for r in rows if first<=r['n']<=last]
    if not selected:raise ValueError('No extracted samples in selected range')
    absent=sorted(({*range(3,21)} & set(range(first,last+1)))-{r['n'] for r in selected})
    if absent:print(f'No extracted complete samples for n={absent}; those sizes cannot be plotted.')
    return selected

# Panel A controls. Include n=19 when source calculations exist.
FIRST_N = 3
LAST_N = 20
N_COLORS = {3:'green',4:'red',5:'yellow',6:'plum',7:'tab:red',8:'darkslategray',
            9:'orange',10:'darkred',11:'tab:cyan',12:'pink',13:'navy',14:'magenta',
            15:'darkorange',16:'rosybrown',17:'gray',18:'black',19:'teal',20:'royalblue'}
N_MARKER_SIZES = {n:340-0*(n-3) for n in range(3,20)}
N_MARKER_SIZES[20] = 170


def load_panel_a(data_path, n20_path, first, last):
    if not 3 <= first <= last <= 20:
        raise ValueError('Require 3 <= first-n <= last-n <= 20')
    roots = [BASE_DIR]
    rows = []
    if first <= 19:
        path = locate_input(data_path, [r/'hf_paircorr_data/cluster_interactions.dat' for r in roots], 'n=3..19 DAT (--nbody-data)')
        small = read_data(path)
        if any(r['n'] not in range(3,20) for r in small):
            raise ValueError('Base DAT must contain only n=3..19')
        rows.extend(small)
        print(f'Panel A n=3..19 input: {path}')
    if first <= 20 <= last:
        path = locate_input(n20_path, [r/'n20_energy_extraction/n20_energy_summary.csv' for r in roots], 'n=20 summary (--n20-data)')
        rows.extend(read_n20_data(path))
        print(f'Panel A n=20 input: {path}')
    return select_range(rows, first, last)


def draw_sotiris(ax, rows):
    x = np.array([r[DIRECT] for r in rows])
    y = np.array([r[SOTIRIS] for r in rows])
    limits = choose_limits(np.concatenate([x,y]), SOTIRIS_LIMITS)
    results = []
    overall = metrics(x,y)
    results.append(dict(Panel='A', Scope='combined', **overall))
    for n in sorted({r['n'] for r in rows}):
        group = [r for r in rows if r['n']==n]
        xx = np.array([r[DIRECT] for r in group])
        yy = np.array([r[SOTIRIS] for r in group])
        result = metrics(xx,yy)
        result['Max_error_cluster'] = group[int(np.argmax(np.abs(yy-xx)))]['sample']
        results.append(dict(Panel='A', Scope=f'n={n}', **result))
        color = N_COLORS[n]
        print(f"Panel A n={n} ({color}): N={result['N']}, R2={result['Pearson_R_squared']:.6f}, "
              f"MAE={result['MAE_kcalmol']:.6f}, Max Error={result['Max_abs_error_kcalmol']:.6f}, "
              f"RMSE={result['RMSE_kcalmol']:.6f} kcal/mol")
        ax.scatter(xx, yy, color=color, s=N_MARKER_SIZES[n], alpha=.8, edgecolors='none', label=fr'$n={n}$', zorder=30-n)
    if DRAW_FIT_A and np.isfinite(overall['Fit_slope']):
        fitx = np.linspace(limits[0], limits[1], 200)
        ax.plot(fitx, overall['Fit_slope']*fitx + overall['Fit_intercept_kcalmol'],
                color=PANEL_A_FIT_COLOR, lw=FIT_WIDTH,
                label='_nolegend_', zorder=2)
        print(f"Panel A fit (all n): y = {overall['Fit_slope']:.6f} x "
              f"{overall['Fit_intercept_kcalmol']:+.6f} kcal/mol")
    ax.plot(limits,limits,'k--',lw=IDENTITY_WIDTH,label='_nolegend_',zorder=1)
    axis_style(ax,limits,LABELS[DIRECT]+' '+UNIT,LABELS[SOTIRIS]+' '+UNIT)
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_ticks(SOTIRIS_MAJOR_TICKS)
        axis.set_major_formatter(StrMethodFormatter('{x:.0f}'))
    handles, labels = ax.get_legend_handles_labels()
    split = PANEL_A_LEGEND_SPLIT
    upper = ax.legend(handles[:split], labels[:split],
                      loc=PANEL_A_UPPER_LEGEND_LOCATION, ncol=1,
                      fontsize=PANEL_A_LEGEND_SIZE,
                      labelspacing=PANEL_A_LEGEND_LABEL_SPACING, frameon=False)
    ax.add_artist(upper)
    if handles[split:]:
        ax.legend(handles[split:], labels[split:],
                  loc=PANEL_A_LOWER_LEGEND_LOCATION, ncol=1,
                  fontsize=PANEL_A_LEGEND_SIZE,
                  labelspacing=PANEL_A_LEGEND_LABEL_SPACING, frameon=False)
    print(f"Panel A combined: N={overall['N']}, R2={overall['Pearson_R_squared']:.6f}, "
          f"MAE={overall['MAE_kcalmol']:.6f}, Max Error={overall['Max_abs_error_kcalmol']:.6f}, "
          f"RMSE={overall['RMSE_kcalmol']:.6f} kcal/mol")
    return pd.DataFrame(results)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    add_input_arguments(p)
    p.add_argument('--reextracted',action='store_true',help='Use fresh LHS tables under data/reextracted; RHS inputs are unchanged')
    p.add_argument('--nbody-data',type=Path,default=None)
    p.add_argument('--n20-data',type=Path,default=None)
    p.add_argument('--first-n',type=int,default=FIRST_N)
    p.add_argument('--last-n',type=int,default=LAST_N)
    p.add_argument('--out-prefix',type=Path,default=OUTPUT_PREFIX)
    a = p.parse_args()
    if a.reextracted:
        a.nbody_data = a.nbody_data or BASE_DIR / 'reextracted/hf_paircorr_data/cluster_interactions.dat'
        a.n20_data = a.n20_data or BASE_DIR / 'reextracted/n20_energy_extraction/n20_energy_summary.csv'
        if a.out_prefix == OUTPUT_PREFIX:
            a.out_prefix = BASE_DIR / 'figures/dd_final_reextracted'
        print('Using freshly extracted LHS tables; archived RHS model tables.')
    else:
        print('Using the copied original plotting tables.')
    try:
        rows = load_panel_a(a.nbody_data,a.n20_data,a.first_n,a.last_n)
        data = load_comparison(a.qm,a.ab_initio,a.two_body,a.three_body)
        fig,axes = plt.subplots(1,2,figsize=FIGSIZE)
        fig.subplots_adjust(left=.07,right=.985,bottom=.20,top=.94,wspace=.30)
        stats_a = draw_sotiris(axes[0],rows)
        matched,stats_b,outliers = draw_comparison(axes[1],data,COMPARISON_LIMITS)
    except (OSError,ValueError) as exc:
        p.error(str(exc))
    prefix = a.out_prefix
    prefix.parent.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(rows).to_csv(f'{prefix}_panel_A_points.csv',index=False)
    stats_a.to_csv(f'{prefix}_panel_A_statistics.csv',index=False)
    save_comparison_tables(Path(str(prefix)+'_panel_B'),matched,stats_b,outliers)
    if SAVE_PLOT:
        for ext in ('png','pdf'):
            fig.savefig(f'{prefix}.{ext}',dpi=DPI,bbox_inches='tight')
    print(f'Results: {prefix.resolve()}')
    print('Panel A uses its selected n-body samples. Panel B matches the same n=20 IDs across all four tables.')
    print('Errors in kcal/mol; R2 is squared Pearson correlation. No outliers removed.')
    if SHOW_PLOT and not a.no_show:
        plt.show()
    else:
        plt.close(fig)


if __name__ == '__main__':
    main()
