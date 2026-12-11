#!/usr/bin/env python3
"""Extract the two original-format energy tables from collected_100_clusters.

Run inside collected_100_clusters:
    python3 extract_collected_energies.py --root . --out extracted_energies

Requires Python 3.9+; no external packages. Checks 20 monomers (19 local copies
each), the full cluster and all 190 dimers. Uses final MP2 total energies.
The .csv reference table is tab-separated, matching the supplied example.
"""
import argparse
import csv
import io
import json
import math
import os
import re
import shlex
import tempfile
from collections import Counter
from dataclasses import dataclass
from decimal import Decimal, getcontext
from itertools import combinations
from pathlib import Path

HARTREE_TO_KCAL = Decimal('627.509474')
N = 20
N_PAIRS = math.comb(N, 2)
NUMBER = r'[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][-+]?\d+)?'
FINAL = re.compile(r'^\s*FINAL SINGLE POINT ENERGY\s+(' + NUMBER + r')\s*$', re.M)
NORMAL = re.compile(r'ORCA TERMINATED NORMALLY', re.I)
FAILURE = re.compile(r'ORCA finished by error termination|SCF NOT CONVERGED|SCF DID NOT CONVERGE|aborting the run', re.I)
MAIN_HEADER = ['Cluster', 'Cluster Energy', 'Monomer Sum', 'Formation Energy (Hartree)', 'Formation Energy (kcal/mol)']
FRAGMENT_HEADER = ['Cluster', 'Fragment', 'Molecule IDs', 'Output', 'Status', 'Energy (Hartree)', 'Method', 'Reason']
MONOMER_HEADER = ['Cluster', 'Monomer', 'Expected copies', 'Found copies', 'Parsed copies', 'Mean energy (Hartree)', 'Energy spread (Hartree)', 'Status', 'Reason']
STATUS_HEADER = ['Cluster', 'Status', 'Found monomer copies', 'Expected monomer copies', 'Parsed jobs', 'Scheduled jobs', 'Expected jobs', 'Expected dimers', 'Errors', 'Reason']


def atom(fields):
    if len(fields) != 4:
        raise ValueError('Expected element and three Cartesian coordinates')
    match = re.fullmatch(r'([A-Za-z]{1,2})(?:\d+|\(\d+\))?', fields[0])
    symbol = match[1].capitalize() if match else {1: 'H', 6: 'C', 8: 'O'}.get(int(fields[0])) if fields[0].isdigit() else None
    if symbol not in {'C', 'H', 'O'}:
        raise ValueError('Invalid acetone atom label: ' + fields[0])
    xyz = tuple(float(v.replace('D', 'E').replace('d', 'e')) for v in fields[1:])
    if not all(math.isfinite(v) for v in xyz):
        raise ValueError('Nonfinite Cartesian coordinate')
    return (symbol, *xyz)


def read_xyz(path):
    lines = path.read_text().splitlines()
    count = int(lines[0])
    if count < 1 or len(lines) < count + 2 or any(line.strip() for line in lines[count + 2:]):
        raise ValueError('Expected one complete XYZ frame: ' + str(path))
    return [atom(line.split()) for line in lines[2:count + 2]]


def same_atoms(actual, expected, tolerance):
    if len(actual) != len(expected):
        return False
    equal = lambda a, b: a[0] == b[0] and max(abs(a[k] - b[k]) for k in (1, 2, 3)) <= tolerance
    if all(equal(a, b) for a, b in zip(actual, expected)):
        return True
    remaining = list(expected)
    for item in actual:
        matches = [i for i, other in enumerate(remaining) if equal(item, other)]
        if len(matches) != 1:
            return False
        remaining.pop(matches[0])
    return True


def keywords(text):
    result = set()
    for line in text.splitlines():
        line = line.split('#', 1)[0].strip()
        if line.startswith('!'):
            result.update(line[1:].upper().split())
    return result


def signature(tokens):
    result = tokens - {'SP', 'ENGRAD', 'RHF'}
    if 'DLPNO-MP2' in result or 'RI-MP2' in result:
        result.discard('MP2')
    return tuple(sorted(result))


def geometry(text, folder):
    """Read neutral-singlet inline or xyzfile geometry, if present."""
    lines = text.splitlines()
    headers = []
    for index, line in enumerate(lines):
        if not line.lstrip().startswith('*'):
            continue
        fields = shlex.split(line.split('#', 1)[0])
        if fields and fields[0].lower() in ('*xyz', '*xyzfile'):
            fields = ['*', fields[0][1:]] + fields[1:]
        if len(fields) >= 4 and fields[0] == '*' and fields[1].lower() in ('xyz', 'xyzfile'):
            headers.append((index, fields))
    if not headers:
        return None
    if len(headers) != 1 or headers[0][1][2:4] != ['0', '1']:
        raise ValueError('Expected one neutral singlet input geometry')
    index, fields = headers[0]
    if fields[1].lower() == 'xyzfile':
        if len(fields) != 5:
            raise ValueError('Invalid xyzfile input')
        reference = Path(fields[4]).expanduser()
        for candidate in (reference if reference.is_absolute() else folder / reference,
                          folder / reference.name, folder / 'geometry.xyz', folder / 'input.xyz'):
            if candidate.is_file():
                return read_xyz(candidate)
        return None
    coords = []
    for line in lines[index + 1:]:
        line = line.split('#', 1)[0].strip()
        if line.startswith('*'):
            if not coords:
                raise ValueError('Empty inline geometry')
            return coords
        if line:
            coords.append(atom(line.split()))
    raise ValueError('Unclosed inline geometry')


@dataclass
class Job:
    energy: Decimal
    method: str
    settings: tuple
    coords: list


def read_job(path, tolerance=1e-3):
    text = path.read_text(errors='replace')
    finals = list(FINAL.finditer(text))
    terminations = list(NORMAL.finditer(text))
    if FAILURE.search(text):
        raise ValueError('SCF failure or ORCA error termination')
    if len(finals) != 1 or not terminations or terminations[-1].start() < finals[0].end():
        raise ValueError('Expected one final single-point energy followed by normal termination')
    energy = Decimal(finals[0][1].replace('D', 'E').replace('d', 'e'))
    if not energy.is_finite():
        raise ValueError('Nonfinite total energy')
    echo = '\n'.join(re.findall(r'^\s*\|\s*\d+>\s?(.*)$', text, re.M))
    inp = path.with_suffix('.inp')
    local = inp.read_text(errors='replace') if inp.is_file() else ''
    echoed_tokens, local_tokens = keywords(echo), keywords(local)
    tokens = echoed_tokens or local_tokens
    if echoed_tokens and local_tokens and signature(echoed_tokens) != signature(local_tokens):
        raise ValueError('Local input keywords differ from the completed output input echo')
    method = next((name for name in ('DLPNO-MP2', 'RI-MP2', 'MP2') if name in tokens), None)
    if method is None or any('OPT' in v or 'FREQ' in v or 'SCS' in v or 'SOS' in v or 'CCSD' in v or 'F12' in v or v == 'MD' for v in tokens):
        raise ValueError('Expected a plain MP2 frozen-geometry single point or energy/gradient calculation')
    completed_geometry = geometry(echo, path.parent) if echo else None
    local_geometry = geometry(local, path.parent) if local else None
    if completed_geometry is not None and local_geometry is not None and not same_atoms(completed_geometry, local_geometry, tolerance):
        raise ValueError('Local input coordinates differ from completed output input echo')
    coords = completed_geometry if completed_geometry is not None else local_geometry
    if coords is None:
        for candidate in (path.parent / 'geometry.xyz', path.with_suffix('.xyz')):
            if candidate.is_file():
                coords = read_xyz(candidate)
                break
    if coords is None:
        raise ValueError('Missing input/echo/XYZ coordinates needed for geometry validation')
    return Job(energy, method, signature(tokens), coords)


def output_path(folder):
    preferred = [folder / name for name in ('input.out', 'geometry.out') if (folder / name).is_file()]
    if len(preferred) == 1:
        return preferred[0]
    outputs = [p for p in folder.glob('*.out') if not p.name.startswith(('slurm-', 'resume_'))]
    if not outputs:
        return folder / 'input.out'  # The missing file is recorded in the audit.
    if len(outputs) != 1:
        raise ValueError('Ambiguous multiple ORCA outputs in ' + str(folder))
    return outputs[0]


def atomic_text(path, content):
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(prefix='.' + path.name, dir=path.parent)
    try:
        with os.fdopen(fd, 'w', encoding='utf-8', newline='') as stream:
            stream.write(content)
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temporary, path)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)


def write_table(path, rows, fields, delimiter=','):
    stream = io.StringIO(newline='')
    writer = csv.DictWriter(stream, fieldnames=fields, delimiter=delimiter)
    writer.writeheader()
    writer.writerows(rows)
    atomic_text(path, stream.getvalue())


def write_results(out, results, statuses, monomers):
    main_rows = []
    dimer_lines = ['Cluster Formation Energy Sums (in Hartree)', '------------------------------------------']
    for row in results:
        main_rows.append(dict(zip(MAIN_HEADER, [row['name'], format(row['cluster'], '.6f'), format(row['monomers'], '.6f'), format(row['formation'], '.6f'), format(row['formation'] * HARTREE_TO_KCAL, '.6f')])))
        dimer_lines.append('%-16s\t%s' % (row['name'], format(row['dimer_sum'], '.8f')))
    write_table(out / 'formation_energies_kcal_mol.csv', main_rows, MAIN_HEADER, '\t')
    atomic_text(out / 'acetone-dimer_cluster_sums.dat', '\n'.join(dimer_lines) + '\n')
    write_table(out / 'cluster_status.csv', statuses, STATUS_HEADER)
    write_table(out / 'failed_clusters.csv', [r for r in statuses if r['Status'] == 'FAIL'], STATUS_HEADER)
    write_table(out / 'monomer_summary.csv', monomers, MONOMER_HEADER)


def extract_cluster(cluster, args, audit):
    errors = []
    parent = cluster / 'monomers'
    expected_ids = set(range(1, N + 1))
    actual_ids = {int(match[1]) for p in parent.iterdir() if p.is_dir() and (match := re.fullmatch(r'm(\d+)', p.name))} if parent.is_dir() else set()
    if actual_ids != expected_ids:
        errors.append('Monomer IDs differ from 1..20; missing=%s extra=%s' % (sorted(expected_ids - actual_ids), sorted(actual_ids - expected_ids)))
    monomer_paths = {}
    for i in range(1, N + 1):
        folder = parent / ('m%03d' % i)
        copies = sorted(p for p in folder.glob('local_dimer_*_monomer_*') if p.is_dir() and re.fullmatch(r'local_dimer_\d+_monomer_[12]', p.name))
        if len(copies) != N - 1:
            errors.append('m%03d: expected 19 local monomer copies; found %d' % (i, len(copies)))
        monomer_paths[i] = [output_path(p) for p in copies]
    expected_pairs = set(combinations(range(1, N + 1), 2))
    dimer_folder = cluster / 'dimers'
    actual_pairs = {tuple(map(int, match.groups())) for p in dimer_folder.iterdir() if p.is_dir() and (match := re.fullmatch(r'm(\d+)_(\d+)', p.name))} if dimer_folder.is_dir() else set()
    if actual_pairs != expected_pairs:
        errors.append('Expected exactly 190 dimer pairs; missing=%s extra=%s' % (sorted(expected_pairs - actual_pairs), sorted(actual_pairs - expected_pairs)))
    full_path = output_path(cluster / 'cluster')
    dimers = {pair: output_path(dimer_folder / ('m%03d_%03d' % pair)) for pair in sorted(expected_pairs)}
    scheduled = 1 + sum(map(len, monomer_paths.values())) + len(dimers)
    checked = parsed = 0

    def load(path, kind, ids, full=None, coords=None):
        nonlocal checked, parsed
        record = dict(zip(FRAGMENT_HEADER, [cluster.name, kind, ';'.join(map(str, ids)), str(path), 'FAIL', '', '', '']))
        try:
            job = read_job(path, args.geometry_tol)
            if full is not None and (job.method != full.method or job.settings != full.settings):
                raise ValueError('Method/basis/SCF keywords differ from full-cluster job')
            if coords is not None and not same_atoms(job.coords, coords, args.geometry_tol):
                raise ValueError('Fragment coordinates differ from frozen monomer geometry')
            record.update(Status='PASS', **{'Energy (Hartree)': str(job.energy), 'Method': job.method})
            parsed += 1
            return job
        except (OSError, ValueError, IndexError, ArithmeticError) as exc:
            record['Reason'] = str(exc)
            errors.append('%s: %s' % (path, exc))
            return None
        finally:
            audit.writerow(record)
            checked += 1
            if checked == 1 or checked % args.progress_every == 0 or checked == scheduled:
                print('  %s: %d/%d output files checked' % (cluster.name, checked, scheduled), flush=True)

    full = load(full_path, 'cluster', range(1, N + 1))
    means, coordinates, monomer_rows = {}, {}, []
    for i, paths in monomer_paths.items():
        energies, reference_coords = [], None
        start_errors = len(errors)
        for path in paths:
            job = load(path, 'monomer', (i,), full, reference_coords)
            if job is not None:
                if Counter(a[0] for a in job.coords) != Counter(C=3, H=6, O=1):
                    errors.append('m%03d is not one C3H6O acetone monomer' % i)
                if reference_coords is None:
                    reference_coords = job.coords
                energies.append(job.energy)
        spread = max(energies) - min(energies) if energies else None
        mean = sum(energies, Decimal(0)) / len(energies) if energies else None
        if spread is not None and spread > args.copy_energy_tol:
            errors.append('m%03d repeated monomer energy spread %s Hartree exceeds %s' % (i, spread, args.copy_energy_tol))
        complete = len(paths) == N - 1 and len(energies) == N - 1 and len(errors) == start_errors
        if complete:
            means[i], coordinates[i] = mean, reference_coords
        monomer_rows.append(dict(zip(MONOMER_HEADER, [cluster.name, 'm%03d' % i, N - 1, len(paths), len(energies), str(mean) if mean is not None else '', str(spread) if spread is not None else '', 'PASS' if complete else 'FAIL', '; '.join(errors[start_errors:]) if not complete else ''])))
    if full is not None and len(coordinates) == N and not same_atoms(full.coords, [a for i in range(1, N + 1) for a in coordinates[i]], args.geometry_tol):
        errors.append('The 20 monomer geometries do not reproduce the full-cluster geometry')
    if full is not None and len(full.coords) != N * 10:
        errors.append('Full cluster does not contain 200 atoms')
    pair_sum = Decimal(0)
    valid_pairs = 0
    for pair, path in dimers.items():
        expected_coords = [a for i in pair for a in coordinates[i]] if all(i in coordinates for i in pair) else None
        job = load(path, 'dimer', pair, full, expected_coords)
        if job is not None and all(i in means for i in pair):
            pair_sum += job.energy - means[pair[0]] - means[pair[1]]
            valid_pairs += 1
    if valid_pairs != N_PAIRS:
        errors.append('Only %d/190 dimer increments could be validated' % valid_pairs)
    status = dict(zip(STATUS_HEADER, [cluster.name, 'FAIL' if errors else 'PASS', sum(map(len, monomer_paths.values())), N * (N - 1), parsed, scheduled, 1 + N * (N - 1) + N_PAIRS, N_PAIRS, len(errors), '; '.join(errors)]))
    if errors:
        return None, status, monomer_rows
    monomer_sum = sum((means[i] for i in range(1, N + 1)), Decimal(0))
    return dict(name=cluster.name, cluster=full.energy, monomers=monomer_sum, formation=full.energy - monomer_sum, dimer_sum=pair_sum), status, monomer_rows


def cluster_ids(value):
    try:
        ids = set()
        for part in value.split(','):
            bounds = [int(v) for v in part.strip().split('-')]
            if len(bounds) == 1:
                ids.add(bounds[0])
            elif len(bounds) == 2 and bounds[0] <= bounds[1]:
                ids.update(range(bounds[0], bounds[1] + 1))
            else:
                raise ValueError()
        if not ids or min(ids) < 0:
            raise ValueError()
        return ids
    except ValueError:
        raise argparse.ArgumentTypeError('Use cluster numbers such as 99 or 1-100 or 1,10,99')


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--root', type=Path, default=Path('.'), help='Directory containing 200_lig_* folders')
    parser.add_argument('--out', type=Path, default=None, help='Default: ROOT/extracted_energies')
    parser.add_argument('--clusters', type=cluster_ids, help='Optional subset, e.g. 99 or 1-100')
    parser.add_argument('--copy-energy-tol', type=Decimal, default=Decimal('0.000001'), help='Maximum allowed energy spread among 19 copies, in Hartree')
    parser.add_argument('--geometry-tol', type=float, default=1e-3, help='Cartesian coordinate tolerance in Angstrom')
    parser.add_argument('--progress-every', type=int, default=50)
    args = parser.parse_args()
    if not args.copy_energy_tol.is_finite() or args.copy_energy_tol < 0 or not math.isfinite(args.geometry_tol) or args.geometry_tol < 0 or args.progress_every < 1:
        parser.error('Tolerances must be finite and nonnegative; progress count must be positive')
    root = args.root.expanduser().resolve()
    out = args.out.expanduser().resolve() if args.out else root / 'extracted_energies'
    if not root.is_dir():
        parser.error('Missing root directory: ' + str(root))
    clusters = sorted((p for p in root.iterdir() if p.is_dir() and re.fullmatch(r'200_lig_\d+', p.name)), key=lambda p: int(p.name.rsplit('_', 1)[1]))
    if args.clusters is not None:
        found = {int(p.name.rsplit('_', 1)[1]) for p in clusters}
        missing = args.clusters - found
        if missing:
            parser.error('Requested cluster directories are missing: ' + str(sorted(missing)))
        clusters = [p for p in clusters if int(p.name.rsplit('_', 1)[1]) in args.clusters]
    if not clusters:
        parser.error('No 200_lig_* cluster folders found under ' + str(root))
    getcontext().prec = 40
    out.mkdir(parents=True, exist_ok=True)
    results, statuses, monomers = [], [], []
    try:
        import fcntl
        with (out / '.extraction.lock').open('a') as lock:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            with (out / 'fragment_energies.csv').open('w', newline='') as stream:
                audit = csv.DictWriter(stream, fieldnames=FRAGMENT_HEADER)
                audit.writeheader()
                for index, cluster in enumerate(clusters, 1):
                    print('Cluster %d/%d: %s (expected 571 output files)' % (index, len(clusters), cluster.name), flush=True)
                    try:
                        result, status, mono_rows = extract_cluster(cluster, args, audit)
                    except (OSError, ValueError, IndexError, ArithmeticError) as exc:
                        result, mono_rows = None, []
                        status = dict(zip(STATUS_HEADER, [cluster.name, 'FAIL', '', 380, '', '', 571, 190, 1, str(exc)]))
                    statuses.append(status)
                    monomers.extend(mono_rows)
                    if result is not None:
                        results.append(result)
                    print('  %s: %s%s' % (cluster.name, status['Status'], ' — ' + status['Reason'][:500] if status['Status'] == 'FAIL' else ''), flush=True)
                    stream.flush()
                    write_results(out, results, statuses, monomers)
            report = dict(root=str(root), out=str(out), found=len(clusters), passed=len(results), failed=len(clusters) - len(results),
                          outputs=['formation_energies_kcal_mol.csv', 'acetone-dimer_cluster_sums.dat'],
                          final_energies='ORCA FINAL SINGLE POINT ENERGY, in Hartree', monomer_reference='Mean of 19 consistent same-geometry copies; each of the 20 monomers counted once',
                          formation='E_cluster - sum_i E_i', dimer_sum='sum_(i<j) [E_ij - E_i - E_j]',
                          hartree_to_kcal_mol=str(HARTREE_TO_KCAL), copy_energy_tolerance_hartree=str(args.copy_energy_tol), geometry_tolerance_angstrom=args.geometry_tol,
                          note='Formatting follows the original files. Formation here means frozen-monomer interaction energy, without isolated-monomer relaxation.')
            atomic_text(out / 'extraction_report.json', json.dumps(report, indent=2) + '\n')
    except BlockingIOError:
        parser.exit(1, 'ERROR: Another extractor is using this output directory.\n')
    except KeyboardInterrupt:
        parser.exit(130, '\nStopped. Completed clusters were checkpointed. Rerunning processes the selected clusters again.\n')
    except (OSError, ValueError, ArithmeticError) as exc:
        parser.exit(1, 'ERROR: %s\n' % exc)
    print('\nFinished: clusters=%d PASS=%d FAIL=%d' % (len(clusters), len(results), len(clusters) - len(results)), flush=True)
    print('Saved: ' + str(out / 'formation_energies_kcal_mol.csv'), flush=True)
    print('Saved: ' + str(out / 'acetone-dimer_cluster_sums.dat'), flush=True)
    if len(results) != len(clusters):
        print('Incomplete/invalid clusters were excluded from both energy tables; see failed_clusters.csv.', flush=True)
        return 1
    return 0


if __name__ == '__main__':
    raise SystemExit(main())

