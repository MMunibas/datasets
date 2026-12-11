#!/usr/bin/env python3
"""Extract HF + pair-correlation and direct MP2 interactions for n=3..20.

Reads the original calculation tree or the portable digital_discovery archive.
Only full clusters, monomers and dimers are needed. Python 3.9+, standard library.
"""
import argparse
import csv
import hashlib
import json
import math
import os
import re
import shlex
import tempfile
from contextlib import contextmanager
from dataclasses import dataclass
from decimal import Decimal
from itertools import combinations
from pathlib import Path

HARTREE_TO_KCAL = Decimal('627.509474')
ENERGY_TOL = Decimal('0.000002')
COPY_TOL = Decimal('0.000001')
NUMBER = r'[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][-+]?\d+)?'
FINAL = re.compile(r'^\s*FINAL SINGLE POINT ENERGY\s+(' + NUMBER + r')\s*$', re.M)
CORRELATION = re.compile(r'^\s*(?:DLPNO-|RI-)?MP2 CORRELATION ENERGY\s*[:=]?\s*(' + NUMBER + r')\s+Eh\b', re.M | re.I)
FIELDS = ['n', 'sample', 'parent', 'molecule_ids', 'hf_interaction_kcal_mol',
          'pair_corr_interaction_kcal_mol', 'sotiris_interaction_kcal_mol',
          'direct_dlpno_interaction_kcal_mol', 'dimer_sum_interaction_kcal_mol',
          'full_corr_interaction_kcal_mol', 'approx_minus_direct_kcal_mol',
          'omitted_higher_corr_kcal_mol', 'N_monomers', 'N_pairs',
          'N_monomer_files', 'Method', 'Geometry_check', 'Source_directory']
RAW_FIELDS = ['n', 'sample', 'fragment', 'molecule_ids', 'output', 'status',
              'HF_Eh', 'MP2_Eh', 'correlation_Eh', 'Method', 'reason']
N20_FIELDS = ['Cluster', 'N', 'N_pairs', 'Geometry_check',
              'Sotiris_formation_kcalmol', 'Full_formation_kcalmol',
              'Dimer_formation_sum_kcalmol', 'HF_interaction_kcalmol',
              'Pair_correlation_interaction_kcalmol', 'Method', 'N_monomer_files']


def dec(value):
    result = Decimal(value.replace('D', 'E').replace('d', 'e'))
    if not result.is_finite():
        raise ValueError('Nonfinite energy')
    return result


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def atomic_text(path, text):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(prefix='.' + path.name, dir=path.parent)
    try:
        with os.fdopen(fd, 'w', encoding='utf-8', newline='') as stream:
            stream.write(text)
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temporary, path)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)


def table(path, rows, fields, delimiter=','):
    import io
    stream = io.StringIO(newline='')
    writer = csv.DictWriter(stream, fieldnames=fields, delimiter=delimiter)
    writer.writeheader()
    writer.writerows(rows)
    atomic_text(path, stream.getvalue())


def size_selection(value):
    try:
        sizes = set()
        for part in value.split(','):
            bounds = [int(v) for v in part.strip().split('-')]
            if len(bounds) == 1:
                sizes.add(bounds[0])
            elif len(bounds) == 2 and bounds[0] <= bounds[1]:
                sizes.update(range(bounds[0], bounds[1] + 1))
            else:
                raise ValueError()
        if not sizes or min(sizes) < 3 or max(sizes) > 20:
            raise ValueError()
        return sorted(sizes)
    except ValueError:
        raise argparse.ArgumentTypeError('Use sizes in 3..20, for example 3-20 or 3,4,20')


def element(label):
    if label.isdigit():
        result = {1: 'H', 6: 'C', 8: 'O'}.get(int(label))
    else:
        match = re.fullmatch(r'([A-Za-z]{1,2})(?:\d+|\(\d+\))?', label)
        result = match[1].capitalize() if match else None
    if result not in {'C', 'H', 'O'}:
        raise ValueError('Invalid acetone atom label: ' + label)
    return result


def atom_row(fields):
    if len(fields) != 4:
        raise ValueError('Expected element and three Cartesian coordinates')
    xyz = tuple(float(v) for v in fields[1:])
    if not all(math.isfinite(v) for v in xyz):
        raise ValueError('Nonfinite coordinate')
    return (element(fields[0]), *xyz)


def read_xyz(path):
    lines = Path(path).read_text().splitlines()
    count = int(lines[0])
    if count < 1 or len(lines) < count + 2 or any(v.strip() for v in lines[count + 2:]):
        raise ValueError('Expected one complete XYZ frame: ' + str(path))
    return [atom_row(line.split()) for line in lines[2:count + 2]]


def same_atoms(actual, expected, tol):
    if len(actual) != len(expected):
        return False
    equal = lambda a, b: a[0] == b[0] and max(abs(a[k] - b[k]) for k in (1, 2, 3)) <= tol
    if all(equal(a, b) for a, b in zip(actual, expected)):
        return True
    remaining = list(expected)
    for atom in actual:
        matches = [i for i, other in enumerate(remaining) if equal(atom, other)]
        if len(matches) != 1:
            return False
        remaining.pop(matches[0])
    return True


def geometry_header(text):
    lines = text.splitlines()
    found = []
    for index, line in enumerate(lines):
        fields = shlex.split(line.split('#', 1)[0], posix=True)
        if fields and fields[0].lower() in ('*xyz', '*xyzfile'):
            fields = ['*', fields[0][1:]] + fields[1:]
        if len(fields) >= 4 and fields[0] == '*' and fields[1].lower() in ('xyz', 'xyzfile'):
            found.append((index, fields))
    if len(found) != 1 or found[0][1][2:4] != ['0', '1']:
        raise ValueError('Expected exactly one neutral singlet xyz/xyzfile input')
    return lines, found[0][0], found[0][1]


def xyz_reference(inp):
    _, _, header = geometry_header(Path(inp).read_text(errors='replace'))
    return header[4] if header[1].lower() == 'xyzfile' and len(header) == 5 else None


def resolve_reference(inp, reference):
    raw = Path(reference).expanduser()
    candidates = [raw if raw.is_absolute() else inp.parent / raw,
                  inp.parent / raw.name, inp.with_suffix('.xyz'),
                  inp.parent / 'geometry.xyz', inp.parent.parent / raw.name]
    for candidate in candidates:
        if candidate.is_file():
            return candidate.resolve()
    raise ValueError('Missing XYZ dependency for ' + str(inp) + ': ' + reference)


def input_geometry(inp, root, coordinate_map):
    text = inp.read_text(errors='replace')
    lines, index, header = geometry_header(text)
    if header[1].lower() == 'xyz':
        atoms = []
        for line in lines[index + 1:]:
            line = line.split('#', 1)[0].strip()
            if line.startswith('*'):
                if not atoms:
                    raise ValueError('Empty input geometry: ' + str(inp))
                return atoms
            if line:
                atoms.append(atom_row(line.split()))
        raise ValueError('Unclosed inline geometry: ' + str(inp))
    if len(header) != 5:
        raise ValueError('Invalid xyzfile input: ' + str(inp))
    try:
        key = inp.relative_to(root).as_posix()
    except ValueError:
        key = ''
    if key in coordinate_map:
        coordinate = (root / coordinate_map[key]).resolve()
        if not coordinate.is_relative_to(root):
            raise ValueError('Coordinate map points outside archive')
        return read_xyz(coordinate)
    return read_xyz(resolve_reference(inp, header[4]))


@dataclass
class Job:
    hf: Decimal
    total: Decimal
    corr: Decimal
    method: str
    signature: tuple
    atoms: list


def read_job(output, root, coordinate_map, geometry_tol):
    inp = output.with_suffix('.inp')
    source = inp.read_text(errors='replace')
    text = output.read_text(errors='replace')
    if re.search(r'ORCA finished by error termination|SCF NOT CONVERGED|SCF DID NOT CONVERGE|aborting the run', text, re.I):
        raise ValueError('SCF failure or ORCA error termination')
    finals = list(FINAL.finditer(text))
    if len(finals) != 1 or text.rfind('ORCA TERMINATED NORMALLY') < finals[0].end():
        raise ValueError('Expected one final SP energy followed by ORCA normal termination')
    keywords = ' '.join(line.lstrip()[1:].split('#', 1)[0] for line in source.splitlines() if line.lstrip().startswith('!'))
    tokens = set(keywords.upper().split())
    if any('CCSD' in t or 'F12' in t or 'SCS' in t or 'SOS' in t or 'OPT' in t or 'FREQ' in t or t == 'MD' for t in tokens):
        raise ValueError('Expected plain frozen-geometry MP2 single point')
    method = next((v for v in ('DLPNO-MP2', 'RI-MP2', 'MP2') if v in tokens), None)
    if method is None:
        raise ValueError('Plain MP2 method missing from input keywords')
    echo = '\n'.join(re.findall(r'^\s*\|\s*\d+>\s?(.*)$', text, re.M))
    echoed_keywords = ' '.join(line.lstrip()[1:].split('#', 1)[0] for line in echo.splitlines() if line.lstrip().startswith('!'))
    if echoed_keywords and set(echoed_keywords.upper().split()) != tokens:
        raise ValueError('Input keywords differ from completed output input echo')
    total = dec(finals[0][1])
    hf_values = []
    for match in re.finditer(r'TOTAL SCF ENERGY', text, re.I):
        window = '\n'.join(text[match.end():].splitlines()[:50])
        found = re.search(r'^\s*Total Energy\s*:\s*(' + NUMBER + r')\s+Eh\b', window, re.M | re.I)
        if found:
            hf_values.append(dec(found[1]))
    e0_values = [dec(v) for v in re.findall(r'^\s*E\(0\)\s*(?::|=|\.\.\.)?\s*(' + NUMBER + r')', text, re.M | re.I)]
    if len(hf_values) > 1 or len(e0_values) > 1:
        raise ValueError('Ambiguous multiple HF references')
    if hf_values and e0_values and abs(hf_values[0] - e0_values[0]) > ENERGY_TOL:
        raise ValueError('Printed SCF and E(0) references disagree')
    correlations = [dec(v) for v in CORRELATION.findall(text)]
    if len(correlations) > 1:
        raise ValueError('Ambiguous multiple MP2 correlation energies')
    hf = (hf_values or e0_values or [None])[0]
    if hf is None:
        if not correlations:
            raise ValueError('HF reference and MP2 correlation energy are both missing')
        hf = total - correlations[0]
    corr = total - hf
    if correlations and abs(corr - correlations[0]) > ENERGY_TOL:
        raise ValueError('HF + printed correlation differs from final MP2 energy')
    if corr > ENERGY_TOL:
        raise ValueError('Unexpected positive plain-MP2 correlation energy')
    atoms = input_geometry(inp, root, coordinate_map)
    if echo:
        try:
            lines, position, header = geometry_header(echo)
        except ValueError:
            header = None
        if header is not None and header[1].lower() == 'xyz':
            echoed_atoms = []
            for line in lines[position + 1:]:
                line = line.split('#', 1)[0].strip()
                if line.startswith('*'):
                    break
                if line:
                    echoed_atoms.append(atom_row(line.split()))
            if not same_atoms(atoms, echoed_atoms, geometry_tol):
                raise ValueError('Input coordinates differ from completed output input echo')
    signature = tokens - {'SP', 'ENGRAD', 'RHF'}
    if method != 'MP2':
        signature.discard('MP2')
    return Job(hf, total, corr, method, tuple(sorted(signature)), atoms)


def one_output(folder):
    preferred = [folder / n for n in ('input.out', 'geometry.out') if (folder / n).is_file()]
    if len(preferred) == 1:
        return preferred[0]
    outputs = [p for p in folder.glob('*.out') if not p.name.startswith(('slurm-', 'resume_')) and p.with_suffix('.inp').is_file()]
    if len(outputs) != 1:
        raise ValueError('Expected one calculation output in ' + str(folder) + '; found ' + str(len(outputs)))
    return outputs[0]


class Layout:
    def __init__(self, root, n20_root=None):
        self.root = Path(root).expanduser().resolve()
        self.n20 = Path(n20_root).expanduser().resolve() if n20_root else (self.root / 'n20' if (self.root / 'n20').is_dir() else self.root / 'collected_20_clusters')
        index = self.root / 'coordinate_map.json'
        self.coordinates = json.loads(index.read_text()) if index.is_file() else {}

    def samples(self, n):
        folder = self.n20 if n == 20 else self.root / ('n%02d' % n)
        pattern = r'(?:200_lig|sample)_\d+' if n == 20 else r'sample_\d+'
        return sorted((p for p in folder.iterdir() if p.is_dir() and re.fullmatch(pattern, p.name)), key=lambda p: int(p.name.rsplit('_', 1)[1])) if folder.is_dir() else []

    def ids(self, sample, n):
        metadata = sample / 'metadata.json'
        if n != 20:
            values = json.loads(metadata.read_text())
            ids = values['molecule_ids_1based']
            if int(values.get('size', n)) != n:
                raise ValueError('Metadata size differs from requested n')
        else:
            ids = set()
            for path in (sample / 'monomers').iterdir():
                match = re.fullmatch(r'm(\d+)', path.name if path.is_dir() else path.stem)
                if match and (path.is_dir() or path.suffix == '.out'):
                    ids.add(int(match[1]))
            ids = sorted(ids)
        if not isinstance(ids, list) or len(ids) != n or len(set(ids)) != n or any(type(i) is not int or not 1 <= i <= 20 for i in ids):
            raise ValueError('Expected %d distinct monomer IDs in 1..20; got %s' % (n, ids))
        return sorted(ids)

    def fragment(self, sample, ids):
        tag = 'm' + '_'.join('%03d' % i for i in ids)
        folders = ('monomers',) if len(ids) == 1 else ('dimer', 'dimers')
        found = []
        for name in folders:
            parent = sample / name
            if (parent / (tag + '.out')).is_file():
                found.append(parent / (tag + '.out'))
            if (parent / tag).is_dir():
                found.append(one_output(parent / tag))
        if len(found) != 1:
            raise ValueError('Expected one output for %s/%s; found %d' % (sample.name, tag, len(found)))
        return found[0]

    def monomers(self, sample, i, n):
        folder = sample / 'monomers' / ('m%03d' % i)
        copies = sorted(p for p in folder.iterdir() if p.is_dir() and re.fullmatch(r'local_dimer_\d+_monomer_[12]', p.name)) if folder.is_dir() else []
        if copies:
            if len(copies) != n - 1:
                raise ValueError('%s: expected %d repeated monomer copies, found %d' % (folder, n - 1, len(copies)))
            if (folder / 'input.out').exists() or (folder.parent / (folder.name + '.out')).exists():
                raise ValueError('Ambiguous single and repeated monomer jobs: ' + str(folder))
            return [one_output(p) for p in copies]
        return [self.fragment(sample, (i,))]


class Extractor:
    def __init__(self, layout, writer, progress_every, small_tol, n20_tol):
        self.layout, self.writer = layout, writer
        self.progress_every = progress_every
        self.small_tol, self.n20_tol = small_tol, n20_tol

    def sample(self, sample, n):
        ids = self.layout.ids(sample, n)
        tol = self.n20_tol if n == 20 else self.small_tol
        full_path = one_output(sample / 'cluster') if (sample / 'cluster').is_dir() else sample / 'geometry.out'
        monomer_paths = {i: self.layout.monomers(sample, i, n) for i in ids}
        total_files = 1 + sum(map(len, monomer_paths.values())) + math.comb(n, 2)
        checked = 0

        def load(path, kind, subset):
            nonlocal checked
            row = dict(n=n, sample=sample.name, fragment=kind, molecule_ids=';'.join(map(str, subset)), output=str(path), status='FAIL', HF_Eh='', MP2_Eh='', correlation_Eh='', Method='', reason='')
            try:
                job = read_job(path, self.layout.root, self.layout.coordinates, tol)
                row.update(status='PASS', HF_Eh=str(job.hf), MP2_Eh=str(job.total), correlation_Eh=str(job.corr), Method=job.method)
                return job
            except (OSError, ValueError, IndexError, ArithmeticError) as exc:
                row['reason'] = str(exc)
                raise
            finally:
                self.writer.writerow(row)
                checked += 1
                if checked == 1 or checked % self.progress_every == 0 or checked == total_files:
                    print('  n=%d %s: %d/%d output files checked' % (n, sample.name, checked, total_files), flush=True)

        full = load(full_path, 'cluster', ids)
        monos = {}
        n_monomer_files = 0
        def consistent(job, expected=None):
            if job.method != full.method or job.signature != full.signature:
                raise ValueError('Method/basis/SCF keyword mismatch against full cluster')
            if expected is not None and not same_atoms(job.atoms, expected, tol):
                raise ValueError('Fragment coordinates differ from frozen monomers')

        for i in ids:
            jobs = []
            for path in monomer_paths[i]:
                job = load(path, 'monomer', (i,))
                consistent(job, jobs[0].atoms if jobs else None)
                if len(job.atoms) != 10 or sorted(a[0] for a in job.atoms) != sorted('CCC' + 'H' * 6 + 'O'):
                    raise ValueError('Monomer is not C3H6O with 10 atoms')
                jobs.append(job)
            if any(max(getattr(j, f) for j in jobs) - min(getattr(j, f) for j in jobs) > COPY_TOL for f in ('hf', 'total', 'corr')):
                raise ValueError('Repeated monomer energies disagree by more than 1e-6 Hartree')
            means = [sum((getattr(j, f) for j in jobs), Decimal(0)) / len(jobs) for f in ('hf', 'total', 'corr')]
            monos[i] = Job(*means, jobs[0].method, jobs[0].signature, jobs[0].atoms)
            n_monomer_files += len(jobs)
        union = [atom for i in ids for atom in monos[i].atoms]
        if not same_atoms(full.atoms, union, tol):
            raise ValueError('Monomer coordinates do not reproduce full-cluster geometry')
        pair_corr = Decimal(0)
        pair_total = Decimal(0)
        for pair in combinations(ids, 2):
            job = load(self.layout.fragment(sample, pair), 'dimer', pair)
            consistent(job, [atom for i in pair for atom in monos[i].atoms])
            pair_corr += job.corr - sum((monos[i].corr for i in pair), Decimal(0))
            pair_total += job.total - sum((monos[i].total for i in pair), Decimal(0))
        mono_hf = sum((monos[i].hf for i in ids), Decimal(0))
        mono_total = sum((monos[i].total for i in ids), Decimal(0))
        mono_corr = sum((monos[i].corr for i in ids), Decimal(0))
        hf_int = full.hf - mono_hf
        direct = full.total - mono_total
        approx = hf_int + pair_corr
        kcal = lambda value: format(value * HARTREE_TO_KCAL, '.10f')
        parent = json.loads((sample / 'metadata.json').read_text()).get('parent', 'unknown') if (sample / 'metadata.json').is_file() else 'unknown'
        row = dict(zip(FIELDS[:12], [n, sample.name, parent, ';'.join(map(str, ids)), kcal(hf_int), kcal(pair_corr), kcal(approx), kcal(direct), kcal(pair_total), kcal(full.corr - mono_corr), kcal(approx - direct), kcal(direct - approx)]))
        row.update(N_monomers=n, N_pairs=math.comb(n, 2), N_monomer_files=n_monomer_files, Method=full.method, Geometry_check='PASS', Source_directory=str(sample))
        return row


def write_results(out, rows, statuses, summaries):
    table(out / 'cluster_interactions_all.dat', rows, FIELDS, '\t')
    table(out / 'hf_paircorr_data/cluster_interactions.dat', [r for r in rows if r['n'] < 20], FIELDS, '\t')
    n20 = [dict(Cluster=r['sample'], N=20, N_pairs=r['N_pairs'], Geometry_check=r['Geometry_check'],
                Sotiris_formation_kcalmol=r['sotiris_interaction_kcal_mol'], Full_formation_kcalmol=r['direct_dlpno_interaction_kcal_mol'],
                Dimer_formation_sum_kcalmol=r['dimer_sum_interaction_kcal_mol'], HF_interaction_kcalmol=r['hf_interaction_kcal_mol'],
                Pair_correlation_interaction_kcalmol=r['pair_corr_interaction_kcal_mol'], Method=r['Method'], N_monomer_files=r['N_monomer_files']) for r in rows if r['n'] == 20]
    table(out / 'n20_energy_extraction/n20_energy_summary.csv', n20, N20_FIELDS)
    table(out / 'sample_status.csv', statuses, ['n', 'sample', 'status', 'reason'])
    table(out / 'failed_samples.csv', [r for r in statuses if r['status'] == 'FAIL'], ['n', 'sample', 'status', 'reason'])
    table(out / 'completion_by_size.csv', summaries, ['n', 'found', 'PASS', 'FAIL', 'state'])


@contextmanager
def extraction_lock(out):
    import fcntl
    with (out / '.extraction.lock').open('a') as stream:
        fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
        try:
            yield
        finally:
            fcntl.flock(stream, fcntl.LOCK_UN)


def run(args):
    layout = Layout(args.root, args.n20_root)
    out = args.out.expanduser().resolve()
    if not layout.root.is_dir():
        raise ValueError('Missing raw-data root: ' + str(layout.root))
    original_table = out / 'hf_paircorr_data/cluster_interactions.dat'
    if original_table.resolve() == (layout.root / 'hf_paircorr_data/cluster_interactions.dat').resolve():
        raise ValueError('Choose a separate --out directory to preserve existing plotting data')
    out.mkdir(parents=True, exist_ok=True)
    rows, statuses, summaries = [], [], []
    (out / 'hf_paircorr_data').mkdir(exist_ok=True)
    with extraction_lock(out), (out / 'fragment_energies.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=RAW_FIELDS)
        writer.writeheader()
        extractor = Extractor(layout, writer, args.progress_every, args.tol, args.n20_tol)
        for n in args.sizes:
            samples = layout.samples(n)
            passed = 0
            for index, sample in enumerate(samples, 1):
                print('n=%d: sample %d/%d (%s)' % (n, index, len(samples), sample.name), flush=True)
                try:
                    rows.append(extractor.sample(sample, n))
                    statuses.append(dict(n=n, sample=sample.name, status='PASS', reason=''))
                    passed += 1
                except (OSError, ValueError, KeyError, IndexError, TypeError, ArithmeticError) as exc:
                    statuses.append(dict(n=n, sample=sample.name, status='FAIL', reason=str(exc)))
                    print('  FAIL: ' + str(exc), flush=True)
                stream.flush()
            state = 'AVAILABLE' if samples else ('NOT_IN_SOURCE' if n == 19 else 'MISSING')
            summaries.append(dict(n=n, found=len(samples), PASS=passed, FAIL=len(samples) - passed, state=state))
            write_results(out, rows, statuses, summaries)
            print('n=%d: found=%d PASS=%d FAIL=%d %s' % (n, len(samples), passed, len(samples) - passed, state), flush=True)
    failed = [r for r in statuses if r['status'] == 'FAIL']
    missing = [r['n'] for r in summaries if r['state'] == 'MISSING']
    report = dict(raw_root=str(layout.root), sizes=args.sizes, complete_samples=len(rows), failed_samples=len(failed),
                  missing_required_sizes=missing, n19_present=any(r['n'] == 19 for r in rows),
                  success=bool(rows) and not failed and not missing,
                  units='interaction energies: kcal/mol; fragment energies: Hartree',
                  reference='Frozen monomers at cluster geometries; no isolated-monomer relaxation energy',
                  note='Compatibility n20 column names contain formation, but values are frozen-monomer interaction energies.')
    atomic_text(out / 'extraction_report.json', json.dumps(report, indent=2) + '\n')
    print('Saved: ' + str(out / 'cluster_interactions_all.dat'), flush=True)
    print('Complete samples=%d; failed=%d; missing required sizes=%s' % (len(rows), len(failed), missing), flush=True)
    return 0 if report['success'] else 1


def main():
    base = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=base.parent, help='Original acetone_nbody_3_to_18 or archive digital_discovery directory')
    parser.add_argument('--n20-root', type=Path, help='Override collected_20_clusters or archive n20')
    parser.add_argument('--out', type=Path, default=base / 'reextracted')
    parser.add_argument('--sizes', type=size_selection, default='3-20')
    parser.add_argument('--tol', type=float, default=1e-6)
    parser.add_argument('--n20-tol', type=float, default=1e-3)
    parser.add_argument('--progress-every', type=int, default=50)
    args = parser.parse_args()
    if args.progress_every < 1 or any(not math.isfinite(t) or t < 0 for t in (args.tol, args.n20_tol)):
        parser.error('Progress count must be positive; coordinate tolerances must be finite and nonnegative')
    try:
        return run(args)
    except (OSError, ValueError, KeyError, ArithmeticError) as exc:
        parser.exit(1, 'ERROR: %s\n' % exc)
    except KeyboardInterrupt:
        parser.exit(130, '\nStopped. Completed size tables are checkpointed; rerun to extract all selected sizes.\n')


if __name__ == '__main__':
    raise SystemExit(main())
