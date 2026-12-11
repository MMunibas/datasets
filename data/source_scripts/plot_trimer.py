#!/usr/bin/env python3
"""Extract and plot complete acetone two-/three-body interaction energies.

Run from acetone_nbody_3_to_18 (no directory renaming needed):
  python3 threebody_analysis.py --extract-n 15,20 --plot-n 3-15,20
  python3 threebody_analysis.py --mode extract --extract-n 20
  python3 threebody_analysis.py --mode plot --plot-n 3-14,20 --show

Existing threebody_plots/energies.csv is merged by (N, Sample). A rechecked
sample that fails is removed from the validated energy table; other samples
and sizes remain. All requested monomers, pairs and triples must be valid.

n03..n18: nNN/sample_XXX/{geometry.out,monomers/,dimer/,trimer/}
n20: collected_20_clusters/200_lig_*/{cluster/,monomers/,dimers/,trimers/}
Collected jobs can be nested as trimers/m001_002_003/input.out; the 19 local
monomer copies under monomers/m001/local_dimer_*/ are checked and averaged.
Flat outputs
are also accepted. Fragment IDs are never inferred from dimer numbering.
CLI progress counts output files separately for each n (e.g. n=3: 1/700).
Interactive terminals update one line for every checked output; redirected logs
print every 50 files or 10 seconds between completed checks. --recheck bypasses
the energy cache for fresh validation; it never runs ORCA.
Dependencies: Python 3.9+; numpy and matplotlib only when plotting.
"""
import argparse
import csv
import json
import math
import re
import sqlite3
import os
import tempfile
import time
import sys
from datetime import datetime
from contextlib import contextmanager
from collections import Counter
from dataclasses import asdict, dataclass
from itertools import combinations
from pathlib import Path

# Defaults are editable here; command-line options override them.
DEFAULT_EXTRACT_NS = '20'
DEFAULT_PLOT_NS = '3-14,20'
DEFAULT_N20_DIRECTORY = 'collected_20_clusters'
PROGRESS_EVERY = 50       # Report after this many fragment checks.
PROGRESS_SECONDS = 10.0  # Also report after this much time between completed checks.
POINT_MARKER = 'o'  # Same symbol for both plotted energy series.
HARTREE_TO_KCAL = 627.509474
GEOMETRY_TOLERANCE_ANGSTROM = 1.e-5
ENERGY_CHECK_TOLERANCE_EH = 2.e-6
REPEATED_MONOMER_TOLERANCE_EH = 1.e-6
N20_GEOMETRY_TOLERANCE_ANGSTROM = 1.e-3  # Same as the original collection checks.
# Editable plotting defaults (or use command-line flags).
FONT_SIZE = 35
LINE_WIDTH = 3.5
MARKER_SIZE = 160
TWO_BODY_COLOR = '#1f77b4'
THREE_BODY_COLOR = '#d62728'
PANEL_COLUMNS = 4
FIGURE_SIZE = (13, 12)  # Restore the original individual-figure dimensions.
OVERVIEW_PANEL_SIZE = (12, 11)

NUMBER = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][-+]?\d+)?"
FINAL_RE = re.compile(r"^\s*FINAL SINGLE POINT ENERGY\s+(" + NUMBER + r")\s*$", re.M)
CORR_RE = re.compile(r"^\s*((?:DLPNO-|RI-)?MP2) CORRELATION ENERGY\s*:\s*(" + NUMBER + r")\s+Eh\b", re.M | re.I)
SCF_RE = re.compile(r"^\s*Total Energy\s*:\s*(" + NUMBER + r")\s+Eh\b", re.M | re.I)
SCF_ALT_RE = re.compile(r"^\s*E\(SCF\)\s*(?:\.\.\.|:|=)\s*(" + NUMBER + r")", re.M | re.I)
FAILURE_RE = re.compile(r"ORCA finished by error termination|SCF NOT CONVERGED|SCF DID NOT CONVERGE|aborting the run", re.I)


@dataclass
class Energy:
    hf: float
    corr: float
    total: float
    hf_source: str
    method: str
    keywords: str


def as_float(text):
    value = float(text.replace("D", "E").replace("d", "e"))
    if not math.isfinite(value):
        raise ValueError("Nonfinite energy")
    return value


def element_symbol(label):
    """Normalize acetone atom labels, including ORCA numeric Z labels."""
    label = label.strip()
    if re.fullmatch(r"\d+", label):
        symbol = {1: "H", 6: "C", 8: "O"}.get(int(label))
    else:
        # Also accept ordinary atom-name suffixes such as C1 in XYZ files.
        found = re.fullmatch(r"([A-Za-z]{1,2})(?:\d+|\(\d+\))?", label)
        symbol = found.group(1).capitalize() if found else None
    if symbol not in {"C", "H", "O"}:
        raise ValueError(f"Unrecognized/non-acetone atom label: {label!r}")
    return symbol


def input_keywords(path, output_text):
    inp = path.with_suffix(".inp")
    if inp.is_file():
        source = inp.read_text(errors="replace")
        return " ".join(line.strip()[1:].split("#", 1)[0].strip()
                        for line in source.splitlines() if line.lstrip().startswith("!"))
    # ORCA echoes input as '|  1> ! DLPNO-MP2 ...'. Never scan its banner.
    return " ".join(re.findall(r"^\s*\|\s*\d+>\s*!(.*)$", output_text, re.M))


def parse_orca(path):
    """Only accept an unambiguous, normally terminated plain MP2 SP job."""
    text = path.read_text(errors="replace")
    if "ORCA TERMINATED NORMALLY" not in text:
        raise ValueError("No ORCA normal termination")
    if FAILURE_RE.search(text):
        raise ValueError("SCF failure or ORCA error termination")
    keywords = input_keywords(path, text)
    echoed = " ".join(re.findall(r"^\s*\|\s*\d+>\s*!(.*)$", text, re.M))
    if echoed and set(echoed.upper().split()) != set(keywords.upper().split()):
        raise ValueError("Local input keywords differ from the completed output input echo")
    tokens = {token.upper() for token in keywords.split()}
    if any("CCSD" in t or "F12" in t or "SCS" in t or "SOS" in t for t in tokens):
        raise ValueError(f"Actual input requests an unsupported scaled/F12/CC variant: {keywords}")
    method = next((name for name in ("DLPNO-MP2", "RI-MP2", "MP2") if name in tokens), "")
    finals = list(FINAL_RE.finditer(text))
    if len(finals) != 1:
        raise ValueError(f"Expected one final SP energy; found {len(finals)}. Optimization/compound/concatenated jobs need explicit selection.")
    if finals[0].end() > text.rfind("ORCA TERMINATED NORMALLY"):
        raise ValueError("Final energy occurs after the last normal termination")
    total = as_float(finals[0].group(1))
    scf_values = SCF_RE.findall(text) or SCF_ALT_RE.findall(text)
    correlations = CORR_RE.findall(text)
    if not method and not keywords and correlations:
        method = correlations[0][0].upper()
    if not method:
        raise ValueError(f"Plain MP2 method not identified from actual input: {keywords!r}")
    if len(correlations) > 1 or len(scf_values) > 1:
        raise ValueError("Multiple SCF/correlation energies; cannot safely select a single SP calculation")
    if correlations:
        corr = as_float(correlations[0][1])
        hf = total - corr
        source = "final_minus_reported_MP2_correlation"
        if scf_values and abs(hf - as_float(scf_values[0])) > ENERGY_CHECK_TOLERANCE_EH:
            raise ValueError("Final total - DLPNO correlation does not match printed SCF energy")
    elif scf_values:
        hf = as_float(scf_values[0])
        corr = total - hf
        source = "printed_SCF_energy"
    else:
        raise ValueError("Neither DLPNO-MP2 CORRELATION ENERGY nor a recognized SCF total was found")
    if corr > ENERGY_CHECK_TOLERANCE_EH:
        raise ValueError("Unexpected positive plain-MP2 correlation energy")
    return Energy(hf, corr, total, source, method, keywords)


def read_xyz(path):
    lines = path.read_text().splitlines()
    count = int(lines[0].strip())
    if len(lines) < count + 2:
        raise ValueError(f"Incomplete XYZ: {path}")
    if any(line.strip() for line in lines[count + 2:]):
        raise ValueError(f"Multiple frames or extra data in XYZ: {path}")
    atoms = []
    for line in lines[2:count + 2]:
        fields = line.split()
        if len(fields) < 4:
            raise ValueError(f"Invalid XYZ atom row: {path}")
        atoms.append((element_symbol(fields[0]), *(as_float(v) for v in fields[1:4])))
    return atoms


def atom_equal(a, b):
    return a[0] == b[0] and max(abs(a[i] - b[i]) for i in (1, 2, 3)) <= GEOMETRY_TOLERANCE_ANGSTROM


def same_atoms(a, b):
    """Compare global coordinates; allow a permutation but no rigid alignment."""
    if len(a) != len(b):
        return False
    if all(atom_equal(x, y) for x, y in zip(a, b)):
        return True
    remaining = list(b)
    for atom in a:
        matches = [i for i, other in enumerate(remaining) if atom_equal(atom, other)]
        if len(matches) != 1:
            return False
        remaining.pop(matches[0])
    return True


def calculation_geometry(output_path):
    """Read the job's input coordinates, then local XYZ/PDB fallbacks."""
    inp = output_path.with_suffix(".inp")
    if inp.is_file():
        lines = inp.read_text(errors="replace").splitlines()
        for index, line in enumerate(lines):
            fields = line.split()
            if fields and fields[0].lower() in ("*xyz", "*xyzfile"):
                fields = ["*", fields[0][1:]] + fields[1:]
            if len(fields) >= 5 and fields[0] == "*" and fields[1].lower() == "xyzfile":
                referenced = Path(fields[4].strip("\"'"))
                if not referenced.is_absolute():
                    referenced = inp.parent / referenced
                if referenced.is_file():
                    return read_xyz(referenced), str(referenced)
            if len(fields) >= 4 and fields[0] == "*" and fields[1].lower() == "xyz":
                atoms = []
                for atom_line in lines[index + 1:]:
                    atom_line = atom_line.split("#", 1)[0].strip()
                    if atom_line.startswith("*"):
                        if not atoms:
                            raise ValueError(f"Empty inline geometry: {inp}")
                        return atoms, str(inp)
                    if atom_line:
                        atom = atom_line.split()
                        if len(atom) != 4:
                            raise ValueError(f"Unsupported inline atom syntax: {inp}")
                        atoms.append((element_symbol(atom[0]), *(as_float(v) for v in atom[1:])))
                raise ValueError(f"Unclosed inline geometry: {inp}")
    stem = output_path.stem.removesuffix("_input")
    for candidate in (output_path.with_suffix(".xyz"),
                      output_path.parent / "geometry.xyz",
                      output_path.parent / f"{stem}.xyz",
                      output_path.parent.parent / f"{stem}.xyz"):
        if candidate.is_file():
            return read_xyz(candidate), str(candidate)
    pdb = output_path.parent / f"{stem}.pdb"
    if pdb.is_file():
        atoms = []
        for line in pdb.read_text().splitlines():
            if line.startswith(("ATOM  ", "HETATM")):
                symbol = line[76:78].strip() or re.sub(r"[^A-Za-z]", "", line[12:16])[:1]
                atoms.append((element_symbol(symbol), *(as_float(line[a:b]) for a, b in ((30, 38), (38, 46), (46, 54)))))
        if atoms:
            return atoms, str(pdb)
    raise ValueError(f"No usable input/XYZ/PDB geometry for {output_path}")



class JobCache:
    """Cache only validated jobs; source timestamps invalidate individual entries."""
    def __init__(self, path, recheck=False):
        self.recheck = recheck
        self.observer = None
        self.hits = 0
        self.parsed = 0
        self.db = sqlite3.connect(path)
        self.db.execute('CREATE TABLE IF NOT EXISTS jobs (path TEXT PRIMARY KEY, stamp TEXT, payload TEXT)')

    @staticmethod
    def stamp(paths):
        return json.dumps(['threebody-v2', GEOMETRY_TOLERANCE_ANGSTROM, [(str(p), p.stat().st_size, p.stat().st_mtime_ns, p.stat().st_ctime_ns) for p in paths]])

    def load(self, output):
        ok = False
        try:
            result = self._load(output)
            ok = True
            return result
        finally:
            if self.observer is not None:
                self.observer.file_checked(output, ok)

    def _load(self, output):
        inp = output.with_suffix('.inp')
        if not inp.is_file():
            raise ValueError(f'Missing input needed to check geometry/method: {inp}')
        stamp = self.stamp([output, inp])
        record = self.db.execute('SELECT stamp,payload FROM jobs WHERE path=?', (str(output),)).fetchone()
        if not self.recheck and record and record[0] == stamp:
            data = json.loads(record[1])
            geometry_source = Path(data['geometry_source'])
            if data['geometry_stamp'] == self.stamp([geometry_source]):
                self.hits += 1
                return Energy(**data['energy']), data['atoms']
        atoms, geometry_source = calculation_geometry(output)
        energy = parse_orca(output)
        text = inp.read_text()
        headers = re.findall(r'^\s*\*\s*xyz(?:file)?\s+(-?\d+)\s+(\d+)\b', text, re.M | re.I)
        if headers != [('0', '1')]:
            raise ValueError(f'Expected one neutral singlet input geometry: {inp}')
        tokens = set(energy.keywords.upper().split())
        if any('OPT' in token or 'FREQ' in token or token == 'MD' for token in tokens):
            raise ValueError(f'Expected frozen-geometry SP/ENGRAD input: {inp}')
        data = {'energy': asdict(energy), 'atoms': atoms, 'geometry_source': geometry_source,
                'geometry_stamp': self.stamp([Path(geometry_source)])}
        self.db.execute('INSERT OR REPLACE INTO jobs VALUES (?,?,?)', (str(output), stamp, json.dumps(data)))
        self.parsed += 1
        return energy, atoms

    def close(self):
        self.db.commit()
        self.db.close()


def scientific_signature(energy):
    tokens = set(energy.keywords.upper().split()) - {'SP', 'ENGRAD', 'RHF'}
    if 'DLPNO-MP2' in tokens or 'RI-MP2' in tokens:
        tokens.discard('MP2')
    return tokens



class CalculationLayout:
    """Resolve paths without moving or modifying any calculation files."""
    def __init__(self, root, collected20):
        self.root = Path(root).expanduser().resolve()
        self.collected20 = Path(collected20).expanduser().resolve()

    @staticmethod
    def number_key(path):
        return int(path.name.rsplit('_', 1)[-1])

    def samples(self, n):
        folder = self.collected20 if n == 20 else self.root / f'n{n:02d}'
        pattern = r'200_lig_\d+' if n == 20 else r'sample_\d+'
        if not folder.is_dir():
            raise ValueError(f'Missing size directory: {folder}')
        result = sorted((p for p in folder.iterdir() if p.is_dir() and
                         re.fullmatch(pattern, p.name)), key=self.number_key)
        if not result:
            raise ValueError(f'No sample directories matching {pattern} in {folder}')
        return result

    @staticmethod
    def one_output(folder):
        """Prefer conventional calculation names; refuse ambiguous output choices."""
        preferred = [folder / name for name in ('input.out', 'geometry.out')]
        preferred = [p for p in preferred if p.is_file()]
        if len(preferred) == 1:
            return preferred[0]
        files = list(folder.glob('*.out')) if folder.is_dir() else []
        # Ignore SLURM logs, but never choose between two calculation outputs.
        files = [p for p in files if not p.name.startswith(('slurm-', 'resume_'))
                 and p.with_suffix('.inp').is_file()]
        if len(files) != 1:
            raise ValueError(f'Expected one calculation output in {folder}; found {len(files)}')
        return files[0]

    def full(self, sample, n):
        return self.one_output(sample / 'cluster') if n == 20 else sample / 'geometry.out'

    def monomer_ids(self, sample, n):
        if n != 20:
            meta = json.loads((sample / 'metadata.json').read_text())
            ids = meta['molecule_ids_1based']
            if int(meta.get('size', n)) != n:
                raise ValueError('Metadata size differs from the requested n')
        else:
            folder = sample / 'monomers'
            if not folder.is_dir():
                raise ValueError(f'Missing monomer directory: {folder}')
            # Accept m001.out or m001/input.out, as used in the two source trees.
            ids = set()
            for p in folder.iterdir():
                match = re.fullmatch(r'm(\d+)', p.name if p.is_dir() else p.stem)
                if match and (p.is_dir() or p.suffix == '.out'):
                    ids.add(int(match[1]))
            ids = sorted(ids)
        if (not isinstance(ids, list) or len(ids) != n or len(set(ids)) != n
                or any(type(i) is not int or i < 1 for i in ids)):
            raise ValueError(f'Expected {n} distinct positive monomer IDs; got {ids}')
        return sorted(ids)

    def monomer_outputs(self, sample, identifier, n):
        folder = sample / 'monomers' / f'm{identifier:03d}'
        repeated = (sorted(p for p in folder.iterdir() if p.is_dir() and
                           re.fullmatch(r'local_dimer_\d+_monomer_[12]', p.name))
                    if folder.is_dir() else [])
        if repeated:
            if n != 20 or len(repeated) != 19:
                raise ValueError(f'{folder}: expected 19 repeated n20 monomer jobs, found {len(repeated)}')
            if (folder / 'input.out').exists() or (folder.parent / f'{folder.name}.out').exists():
                raise ValueError(f'Ambiguous single and repeated monomer jobs in {folder}')
            return [self.one_output(p) for p in repeated]
        return [self.fragment(sample, (identifier,))]

    def fragment(self, sample, ids):
        order = len(ids)
        folders = {1: ('monomers',), 2: ('dimer', 'dimers'),
                   3: ('trimer', 'trimers')}[order]
        name = 'm' + '_'.join(f'{i:03d}' for i in ids)
        found = []
        for folder in folders:
            parent = sample / folder
            flat = parent / f'{name}.out'
            if flat.is_file():
                found.append(flat)
            nested = parent / name
            if nested.is_dir():
                found.append(self.one_output(nested))
        if len(found) != 1:
            raise ValueError(f'Expected one output for {sample.name}/{name}; found {len(found)}')
        return found[0]


def progress_message(message):
    print(f'[{datetime.now():%Y-%m-%d %H:%M:%S}] {message}', flush=True)


def elapsed_text(seconds):
    seconds = int(seconds)
    hours, remainder = divmod(seconds, 3600)
    minutes, seconds = divmod(remainder, 60)
    return f'{hours:02d}:{minutes:02d}:{seconds:02d}'


class OutputFileProgress:
    """One counter per n: in-place for terminals, periodic lines in redirected logs."""
    def __init__(self, n, samples, total, cache, every=PROGRESS_EVERY,
                 interval=PROGRESS_SECONDS, enabled=True):
        self.n, self.samples, self.total, self.cache = n, samples, total, cache
        self.every, self.interval, self.enabled = every, interval, enabled
        self.done = self.failed = 0
        self.started = self.last = time.monotonic()
        self.is_terminal = sys.stdout.isatty()
        self.line_open = False
        self.name, self.index, self.stage = '', 0, 'starting'
        self.hits, self.parsed = cache.hits, cache.parsed
        if enabled:
            progress_message(f'n={n}: checking {total} required output files across {samples} samples')

    def sample(self, sample, index):
        self.name, self.index = sample.name, index
        self.stage = 'metadata'

    def update(self, stage, done, total, detail=''):
        self.stage = stage

    def file_checked(self, path, ok):
        self.done += 1
        self.failed += int(not ok)
        now = time.monotonic()
        if self.enabled and (self.is_terminal or self.done == 1 or self.done == self.total
                             or self.done % self.every == 0 or now - self.last >= self.interval):
            message = (f'n={self.n}: {self.done}/{self.total} output files checked '
                       f'| sample {self.index}/{self.samples} {self.name} '
                       f'| {self.stage} | elapsed {elapsed_text(now - self.started)} '
                       f'| cached={self.cache.hits - self.hits}, parsed={self.cache.parsed - self.parsed}')
            if self.is_terminal:
                print('\r\033[2K' + message, end='', flush=True)
                self.line_open = True
            else:
                progress_message(message)
            self.last = now

    def newline(self):
        if self.line_open:
            print(flush=True)
            self.line_open = False

    def finish(self, state):
        self.newline()
        if self.enabled:
            progress_message(f'n={self.n} [{self.index}/{self.samples}] {self.name}: {state}')

    def summary(self):
        self.newline()
        if self.enabled:
            progress_message(f'n={self.n}: checked {self.done}/{self.total} required output files; '
                             f'failed file checks={self.failed}. '
                             'Samples that fail early may leave other required files unchecked.')


def expected_output_count(layout, sample, n):
    # Full cluster + monomer jobs + all pairs + all triples. At n=3 the
    # full-cluster output itself supplies the trimer energy and is read once.
    monomer_jobs = n
    if n == 20:
        folder = sample / 'monomers'
        for mono in folder.iterdir() if folder.is_dir() else ():
            if mono.is_dir() and re.fullmatch(r'm\d+', mono.name):
                if any(p.is_dir() and re.fullmatch(r'local_dimer_\d+_monomer_[12]', p.name)
                       for p in mono.iterdir()):
                    monomer_jobs += 18  # 19 copies replace one unique monomer output.
    return 1 + monomer_jobs + math.comb(n, 2) + (math.comb(n, 3) if n > 3 else 0)


class ThreeBodyExtractor:
    """Validate geometries/settings and evaluate irreducible total-energy increments."""
    def __init__(self, layout, cache, n20_tolerance=N20_GEOMETRY_TOLERANCE_ANGSTROM):
        self.layout, self.cache = layout, cache
        self.n20_tolerance = n20_tolerance

    def extract(self, sample, n, progress=None):
        global GEOMETRY_TOLERANCE_ANGSTROM
        previous = GEOMETRY_TOLERANCE_ANGSTROM
        if n == 20:
            GEOMETRY_TOLERANCE_ANGSTROM = self.n20_tolerance
        try:
            return self._extract(sample, n, progress)
        finally:
            GEOMETRY_TOLERANCE_ANGSTROM = previous

    def _extract(self, sample, n, progress=None):
        def report(stage, done, total, detail=''):
            if progress is not None:
                progress.update(stage, done, total, detail)

        report('metadata and monomer identities', 0, 1)
        ids = self.layout.monomer_ids(sample, n)
        report('metadata and monomer identities', 1, 1)
        full_path = self.layout.full(sample, n)
        report('full-cluster energy and geometry', 0, 1, str(full_path))
        full, full_atoms = self.cache.load(full_path)
        report('full-cluster energy and geometry', 1, 1)
        signature = scientific_signature(full)
        monos, mono_atoms = {}, {}

        def job(path, expected=None):
            energy, atoms = self.cache.load(path)
            if energy.method != full.method or scientific_signature(energy) != signature:
                raise ValueError(f'Method/basis keywords differ from full cluster: {path}')
            if expected is not None and not same_atoms(atoms, expected):
                raise ValueError(f'Coordinates differ from frozen monomers: {path}')
            return energy, atoms

        report('locating monomer outputs', 0, len(ids))
        monomer_paths = {}
        for index, i in enumerate(ids, 1):
            monomer_paths[i] = self.layout.monomer_outputs(sample, i, n)
            report('locating monomer outputs', index, len(ids))
        total_monomer_files = sum(len(paths) for paths in monomer_paths.values())
        report('monomer files', 0, total_monomer_files)
        checked_monomer_files = 0
        monomer_files = 0
        for i in ids:
            paths = monomer_paths[i]
            energies, reference_atoms = [], None
            for path in paths:
                energy, atoms = job(path, reference_atoms)
                if len(atoms) != 10 or Counter(a[0] for a in atoms) != Counter(C=3, H=6, O=1):
                    raise ValueError(f'm{i:03d} is not one C3H6O acetone monomer')
                if reference_atoms is None:
                    reference_atoms = atoms
                energies.append(energy)
                checked_monomer_files += 1
                report('monomer files', checked_monomer_files, total_monomer_files,
                       f'm{i:03d} copy {len(energies)}/{len(paths)}')
            spreads = [max(getattr(e, field) for e in energies) -
                       min(getattr(e, field) for e in energies) for field in ('hf', 'corr', 'total')]
            if max(spreads) > REPEATED_MONOMER_TOLERANCE_EH:
                raise ValueError(f'm{i:03d}: repeated monomer energy spread {max(spreads):.3e} Eh exceeds tolerance')
            means = [math.fsum(getattr(e, field) for e in energies) / len(energies)
                     for field in ('hf', 'corr', 'total')]
            monos[i] = Energy(*means, f'mean_of_{len(energies)}_consistent_copies',
                              energies[0].method, energies[0].keywords)
            mono_atoms[i] = reference_atoms
            monomer_files += len(energies)
        report('full-cluster coordinate matching', 0, 1)
        union = [atom for i in ids for atom in mono_atoms[i]]
        if not same_atoms(full_atoms, union):
            raise ValueError('Monomer coordinates do not reproduce the full-cluster input')
        report('full-cluster coordinate matching', 1, 1)
        pair2 = {}
        n_pairs = math.comb(n, 2)
        report('dimers', 0, n_pairs)
        for pair in combinations(ids, 2):
            energy, _ = job(self.layout.fragment(sample, pair),
                            [atom for i in pair for atom in mono_atoms[i]])
            pair2[pair] = energy.total - math.fsum(monos[i].total for i in pair)
            report('dimers', len(pair2), n_pairs, 'm' + '_'.join(f'{i:03d}' for i in pair))
        delta3 = []
        n_triples = math.comb(n, 3)
        report('trimers', 0, n_triples)
        for triple in combinations(ids, 3):
            if n == 3:
                trimer = full
            else:
                trimer, _ = job(self.layout.fragment(sample, triple),
                                [atom for i in triple for atom in mono_atoms[i]])
            delta3.append(math.fsum([trimer.total,
                                   -math.fsum(monos[i].total for i in triple),
                                   -math.fsum(pair2[p] for p in combinations(triple, 2))]))
            report('trimers', len(delta3), n_triples, 'm' + '_'.join(f'{i:03d}' for i in triple))
        report('summing interaction energies', 0, 1)
        mono_sum = math.fsum(e.total for e in monos.values())
        pair_sum, three_sum = math.fsum(pair2.values()), math.fsum(delta3)
        if len(pair2) != math.comb(n, 2) or len(delta3) != math.comb(n, 3):
            raise ValueError('Incomplete dimer/trimer combination coverage')
        report('summing interaction energies', 1, 1)
        return {'N': n, 'Sample': sample.name, 'Method': full.method,
                'Full_cluster_total_Eh': full.total, 'Monomer_total_sum_Eh': mono_sum,
                'Cluster_interaction_kcalmol': (full.total - mono_sum) * HARTREE_TO_KCAL,
                'Dimer_interaction_sum_kcalmol': pair_sum * HARTREE_TO_KCAL,
                'Three_body_correction_sum_kcalmol': three_sum * HARTREE_TO_KCAL,
                'Dimer_plus_three_body_kcalmol': math.fsum([pair_sum, three_sum]) * HARTREE_TO_KCAL,
                'N_monomers': len(monos), 'N_dimers': len(pair2), 'N_trimers': len(delta3),
                'N_monomer_files': monomer_files,
                'Expected_dimers': math.comb(n, 2), 'Expected_trimers': math.comb(n, 3),
                'Combination_check': 'PASS', 'Normal_termination_check': 'PASS',
                'Geometry_check': 'PASS', 'Monomer_copy_check': 'PASS',
                'Source_directory': str(sample)}


ENERGY_COLUMNS = ['N', 'Sample', 'Method', 'Full_cluster_total_Eh', 'Monomer_total_sum_Eh',
                  'Cluster_interaction_kcalmol', 'Dimer_interaction_sum_kcalmol',
                  'Three_body_correction_sum_kcalmol', 'Dimer_plus_three_body_kcalmol',
                  'N_monomers', 'N_dimers', 'N_trimers', 'Source_directory']
STATUS_COLUMNS = ['N', 'Sample', 'Status', 'Reason']


def atomic_csv(path, rows, columns):
    """Do not expose partially written CSV files if interrupted."""
    path = Path(path)
    fd, name = tempfile.mkstemp(prefix=f'.{path.name}.', dir=path.parent, text=True)
    try:
        with os.fdopen(fd, 'w', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=columns)
            writer.writeheader()
            writer.writerows(rows)
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(name, path)
    finally:
        if os.path.exists(name):
            os.unlink(name)


class EnergyStore:
    """Merge into the user's existing energies.csv; preserve unselected results."""
    def __init__(self, out, source=None):
        self.out = out
        self.energy_path = Path(source) if source else out / 'energies.csv'
        self.rows = self.read(self.energy_path, ENERGY_COLUMNS) if self.energy_path.exists() else []
        self.status = self.read(out / 'status.csv', STATUS_COLUMNS) if (out / 'status.csv').exists() else []
        self.data = self.index(self.rows)
        self.checks = self.index(self.status)
        for row in self.rows:
            if not 3 <= int(row['N']) <= 20:
                raise ValueError(f'Invalid saved N: {row["N"]}')
            for key in ENERGY_COLUMNS:
                if key.endswith(('_Eh', '_kcalmol')):
                    as_float(row[key])

    @staticmethod
    def read(path, required):
        with path.open(newline='') as stream:
            reader = csv.DictReader(stream)
            missing = set(required) - set(reader.fieldnames or [])
            if missing:
                raise ValueError(f'Missing columns in {path}: {sorted(missing)}')
            return list(reader)

    @staticmethod
    def key(row):
        return int(row['N']), row['Sample']

    @classmethod
    def index(cls, rows):
        result = {}
        for row in rows:
            key = cls.key(row)
            if key in result:
                raise ValueError(f'Duplicate saved sample key: {key}')
            result[key] = row
        return result

    def record(self, n, sample, row=None, reason=''):
        key = (n, sample.name)
        if row is None:
            self.data.pop(key, None)  # Failed rechecks cannot remain in validated data.
        else:
            self.data[key] = row
        self.checks[key] = {'N': n, 'Sample': sample.name,
                            'Status': 'PASS' if row is not None else 'FAIL', 'Reason': reason}

    def save(self):
        rows = [self.data[key] for key in sorted(self.data)]
        statuses = [self.checks[key] for key in sorted(self.checks)]
        # Preserve any extra user columns in previously saved rows.
        columns = list(dict.fromkeys(ENERGY_COLUMNS + [k for r in rows for k in r]))
        status_columns = list(dict.fromkeys(STATUS_COLUMNS + [k for r in statuses for k in r]))
        atomic_csv(self.out / 'energies.csv', rows, columns)
        atomic_csv(self.out / 'status.csv', statuses, status_columns)

    def selected(self, sizes):
        return [row for key, row in sorted(self.data.items()) if key[0] in sizes]


@contextmanager
def extraction_lock(out):
    """Linux lock for simultaneous extraction processes; released automatically."""
    import fcntl
    with (out / '.extraction.lock').open('a') as stream:
        try:
            fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise ValueError(f'Another extractor is writing to {out}') from None
        try:
            yield
        finally:
            fcntl.flock(stream, fcntl.LOCK_UN)


class ExtractionRunner:
    def __init__(self, layout, out, n20_tolerance=N20_GEOMETRY_TOLERANCE_ANGSTROM,
                 progress_every=PROGRESS_EVERY, progress_seconds=PROGRESS_SECONDS, quiet_progress=False,
                 recheck=False):
        self.layout, self.out = layout, out
        self.n20_tolerance = n20_tolerance
        self.progress_every, self.progress_seconds = progress_every, progress_seconds
        self.quiet_progress = quiet_progress
        self.recheck = recheck

    def run(self, sizes):
        # Preflight every requested size before changing the saved results.
        started = time.monotonic()
        if not self.quiet_progress:
            progress_message(f'Discovering samples for extraction: {sizes}')
        planned = [(n, self.layout.samples(n)) for n in sizes]
        if not self.quiet_progress:
            for n, samples in planned:
                progress_message(f'n={n}: found {len(samples)} sample directories')
        with extraction_lock(self.out):
            if not self.quiet_progress:
                progress_message(f'Loading saved energy table: {self.out / "energies.csv"}')
            store = EnergyStore(self.out)
            if not self.quiet_progress:
                progress_message(f'Loaded {len(store.data)} saved samples; opening ORCA cache')
                if self.recheck:
                    progress_message('Fresh validation requested: cached energies will be bypassed')
            cache = JobCache(self.out / 'orca_energy_cache.sqlite', recheck=self.recheck)
            extractor = ThreeBodyExtractor(self.layout, cache, self.n20_tolerance)
            try:
                for n, samples in planned:
                    good = 0
                    total_files = sum(expected_output_count(self.layout, sample, n) for sample in samples)
                    progress = OutputFileProgress(n, len(samples), total_files, cache,
                                                  self.progress_every, self.progress_seconds,
                                                  not self.quiet_progress)
                    cache.observer = progress
                    for index, sample in enumerate(samples, 1):
                        progress.sample(sample, index)
                        try:
                            row = extractor.extract(sample, n, progress)
                        except (OSError, ValueError, KeyError, IndexError, TypeError) as exc:
                            store.record(n, sample, reason=str(exc))
                            progress.newline()
                            print(f'n={n} {sample.name}: FAIL {exc}', flush=True)
                            progress.finish('FAIL')
                        else:
                            store.record(n, sample, row)
                            good += 1
                            progress.finish('PASS')
                        if index % 10 == 0:
                            cache.db.commit()
                            store.save()
                            if not self.quiet_progress:
                                progress_message(f'Checkpoint saved: {self.out / "energies.csv"} and status.csv')
                            print(f'n={n}: checked {index}/{len(samples)}, complete={good}', flush=True)
                    progress.summary()
                    cache.observer = None
                    cache.db.commit()
                    store.save()
                    print(f'n={n}: COMPLETE {good}/{len(samples)}; '
                          f'expected per sample: {n} monomers, {math.comb(n, 2)} dimers, '
                          f'{math.comb(n, 3)} trimers', flush=True)
            finally:
                if cache.observer is not None:
                    cache.observer.newline()
                cache.close()
                store.save()
        if not self.quiet_progress:
            progress_message(f'Extraction finished in {elapsed_text(time.monotonic() - started)}; '
                             f'cached={cache.hits}, parsed={cache.parsed}')
        return store


class CorrelationPlotter:
    """Plot saved energies only; never open raw ORCA files."""
    SERIES = [('Dimer sum', 'Dimer_interaction_sum_kcalmol'),
              ('Dimer sum + three-body', 'Dimer_plus_three_body_kcalmol')]

    def __init__(self, args):
        self.args = args

    @staticmethod
    def metrics(x, y):
        import numpy as np
        residual = y - x
        variance = np.sum((x - np.mean(x)) ** 2)
        pearson = (float(np.corrcoef(x, y)[0, 1] ** 2)
                   if len(x) > 1 and np.ptp(x) > 0 and np.ptp(y) > 0 else '')
        return {'R2': float(1 - np.sum(residual ** 2) / variance) if variance > 0 else '',
                'Pearson_R_squared': pearson,
                'MAE_kcalmol': float(np.mean(np.abs(residual))),
                'RMSE_kcalmol': float(np.sqrt(np.mean(residual ** 2)))}

    def plot(self, store, sizes):
        import numpy as np
        import matplotlib
        args = self.args
        if not args.show:
            matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        from matplotlib.ticker import AutoMinorLocator, MaxNLocator
        if not args.quiet_progress:
            progress_message(f'Preparing plots for n={sizes} using saved energies')
        rows = store.selected(sizes)
        if not rows:
            raise ValueError('No saved complete samples for the requested plotting sizes')
        available = {int(r['N']) for r in rows}
        absent = sorted(set(sizes) - available)
        if absent:
            print(f'No saved complete data for n={absent}; these panels will be empty.')
        plt.rcParams.update({'font.size': args.font_size, 'axes.labelsize': args.font_size,
                             'xtick.labelsize': args.font_size, 'ytick.labelsize': args.font_size,
                             'axes.linewidth': args.line_width, 'pdf.fonttype': 42})
        cols = min(args.columns, len(sizes))
        nr = math.ceil(len(sizes) / cols)
        overview, axes = plt.subplots(nr, cols, figsize=(args.overview_panel_size[0] * cols, args.overview_panel_size[1] * nr), squeeze=False)
        metrics = []

        def panel(ax, selected, title):
            ax.set_title(title, fontweight='bold', pad=18)
            ax.set_xlabel('Cluster interaction energy (kcal/mol)', labelpad=14)
            ax.set_ylabel('Interaction energy sum (kcal/mol)', labelpad=14)
            ax.tick_params(which='major', width=args.tick_width, length=args.tick_length)
            ax.tick_params(which='minor', width=args.minor_tick_width, length=args.minor_tick_length)
            ax.xaxis.set_major_locator(MaxNLocator(args.major_ticks))
            ax.yaxis.set_major_locator(MaxNLocator(args.major_ticks))
            ax.xaxis.set_minor_locator(AutoMinorLocator(args.minor_divisions))
            ax.yaxis.set_minor_locator(AutoMinorLocator(args.minor_divisions))
            if not selected:
                ax.text(.5, .5, 'No complete samples', ha='center', va='center',
                        transform=ax.transAxes, fontsize=args.font_size * .65)
                if args.limits:
                    ax.set_xlim(*args.limits); ax.set_ylim(*args.limits)
                ax.set_box_aspect(1)
                return
            x = np.array([float(r['Cluster_interaction_kcalmol']) for r in selected])
            ys = [np.array([float(r[field]) for r in selected]) for _, field in self.SERIES]
            if args.limits:
                lo, hi = args.limits
            else:
                lo, hi = min(a.min() for a in [x] + ys), max(a.max() for a in [x] + ys)
                pad = max((hi - lo) * .08, .1)
                lo, hi = lo - pad, hi + pad
            ax.plot([lo, hi], [lo, hi], color='black', linestyle='--',
                    linewidth=args.reference_width, label='1:1', zorder=1)
            for (label, _), y, color in zip(self.SERIES, ys, [args.pair_color, args.three_color]):
                ax.scatter(x, y, s=args.marker_size, color=color, marker=args.marker,
                           alpha=.75, edgecolors='none', label=label, zorder=2)
                if args.fit and len(x) > 1 and np.ptp(x) > 0:
                    slope, intercept = np.polyfit(x, y, 1)
                    line_x = np.array([lo, hi])
                    ax.plot(line_x, slope * line_x + intercept, color=color,
                            linewidth=args.line_width, label='_nolegend_', zorder=1)
            ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
            ax.set_aspect('equal', adjustable='box')
            ax.legend(loc='best', fontsize=args.font_size * .62, frameon=False)

        for idx, n in enumerate(sizes):
            if not args.quiet_progress:
                progress_message(f'Plot [{idx + 1}/{len(sizes)}]: n={n}')
            selected = [r for r in rows if int(r['N']) == n]
            panel(axes.flat[idx], selected, f'n={n}')
            figure, axis = plt.subplots(figsize=args.figure_size)
            panel(axis, selected, f'n={n}')
            figure.tight_layout()
            for suffix in ('png', 'pdf'):
                figure.savefig(args.out / f'n{n:02d}_two_vs_three_body.{suffix}',
                               dpi=args.dpi, bbox_inches='tight')
                if not args.quiet_progress:
                    progress_message(f'Saved {args.out / f"n{n:02d}_two_vs_three_body.{suffix}"}')
            if not args.show:
                plt.close(figure)
            if selected:
                x = np.array([float(r['Cluster_interaction_kcalmol']) for r in selected])
                for label, field in self.SERIES:
                    y = np.array([float(r[field]) for r in selected])
                    entry = {'N': n, 'Series': label, 'Samples': len(selected), **self.metrics(x, y)}
                    metrics.append(entry)
                    print(f'n={n} {label}: N={len(selected)}, '
                          f'R2(identity)={entry["R2"]}, Pearson_R_squared={entry["Pearson_R_squared"]}, '
                          f'MAE={entry["MAE_kcalmol"]:.6f}, RMSE={entry["RMSE_kcalmol"]:.6f} kcal/mol')
        for idx in range(len(sizes), nr * cols):
            axes.flat[idx].set_visible(False)
        if not args.quiet_progress:
            progress_message('Preparing overview figure')
        overview.tight_layout(pad=2, w_pad=2, h_pad=2)
        contiguous = sizes == list(range(sizes[0], sizes[-1] + 1))
        stem = (f'n{sizes[0]:02d}_to_n{sizes[-1]:02d}_overview' if contiguous else
                '_'.join(f'n{n:02d}' for n in sizes) + '_overview')
        for suffix in ('png', 'pdf'):
            overview.savefig(args.out / f'{stem}.{suffix}', dpi=args.dpi, bbox_inches='tight')
            if not args.quiet_progress:
                progress_message(f'Saved {args.out / f"{stem}.{suffix}"}')
        # Update only the plotted sizes in metrics.csv, like the energy table.
        path = args.out / 'metrics.csv'
        prior = []
        if path.exists():
            with path.open(newline='') as stream:
                prior = [r for r in csv.DictReader(stream) if int(r['N']) not in sizes]
        combined = sorted(prior + metrics, key=lambda r: (int(r['N']), r['Series']))
        if combined:
            columns = list(dict.fromkeys(list(metrics[0]) + [k for r in combined for k in r]))
            atomic_csv(path, combined, columns)
        if not args.quiet_progress:
            progress_message(f'Saved statistics: {args.out / "metrics.csv"}')
        if args.show:
            if not args.quiet_progress:
                progress_message('Displaying figures; close the windows to finish')
            plt.show()
        plt.close('all')


def size_selection(value):
    """Accept 3-14,20 or 3,6,15,20; retain gaps rather than filling them."""
    result = set()
    try:
        for part in value.split(','):
            match = re.fullmatch(r'\s*(\d+)(?:\s*-\s*(\d+))?\s*', part)
            if not match:
                raise ValueError
            start, end = int(match[1]), int(match[2] or match[1])
            if not 3 <= start <= end <= 20:
                raise ValueError
            result.update(range(start, end + 1))
    except ValueError:
        raise argparse.ArgumentTypeError('Use sizes in 3..20, e.g. 3-14,20 or 15,20') from None
    return sorted(result)


def main():
    global GEOMETRY_TOLERANCE_ANGSTROM
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--mode', choices=['extract', 'plot', 'both'], default='both')
    parser.add_argument('--root', type=Path, default=Path('.'))
    parser.add_argument('--n20-root', type=Path, help='Default: ROOT/collected_20_clusters')
    parser.add_argument('--extract-n', type=size_selection, default=DEFAULT_EXTRACT_NS,
                        help='Sizes to extract, e.g. 15,20; default: %(default)s')
    parser.add_argument('--plot-n', type=size_selection, default=DEFAULT_PLOT_NS,
                        help='Sizes to plot, independently of extraction; default: %(default)s')
    parser.add_argument('--out', type=Path, default=Path('threebody_plots'))
    parser.add_argument('--from-data', type=Path,
                        help='Plot an existing energy table only; implies --mode plot')
    parser.add_argument('--show', action='store_true')
    parser.add_argument('--recheck', action='store_true', help='Read and validate every selected ORCA output again, bypassing cached energies; never runs ORCA')
    parser.add_argument('--figure-size', type=float, nargs=2, default=FIGURE_SIZE, metavar=('WIDTH', 'HEIGHT'))
    parser.add_argument('--overview-panel-size', type=float, nargs=2, default=OVERVIEW_PANEL_SIZE, metavar=('WIDTH', 'HEIGHT'))
    parser.add_argument('--progress-every', type=int, default=PROGRESS_EVERY,
                        help='Redirected-log update frequency; terminals update for every output (default: 50)')
    parser.add_argument('--progress-seconds', type=float, default=PROGRESS_SECONDS,
                        help='Also report after N seconds between completed checks (default: 10)')
    parser.add_argument('--quiet-progress', action='store_true', help='Suppress detailed progress messages')
    parser.add_argument('--tol', type=float, default=GEOMETRY_TOLERANCE_ANGSTROM, help='n03..n18 coordinate tolerance in Angstrom')
    parser.add_argument('--n20-tol', type=float, default=N20_GEOMETRY_TOLERANCE_ANGSTROM,
                        help='n20 coordinate tolerance; default 0.001 Angstrom, matching original collection')
    parser.add_argument('--font-size', type=float, default=FONT_SIZE)
    parser.add_argument('--line-width', type=float, default=LINE_WIDTH)
    parser.add_argument('--reference-width', type=float, default=LINE_WIDTH)
    parser.add_argument('--marker-size', type=float, default=MARKER_SIZE)
    parser.add_argument('--marker', default=POINT_MARKER)
    parser.add_argument('--pair-color', default=TWO_BODY_COLOR)
    parser.add_argument('--three-color', default=THREE_BODY_COLOR)
    parser.add_argument('--fit', action='store_true', help='Optional fit lines in the same series colors')
    parser.add_argument('--tick-width', type=float, default=LINE_WIDTH)
    parser.add_argument('--tick-length', type=float, default=10)
    parser.add_argument('--minor-tick-width', type=float, default=LINE_WIDTH * .6)
    parser.add_argument('--minor-tick-length', type=float, default=5)
    parser.add_argument('--major-ticks', type=int, default=3)
    parser.add_argument('--minor-divisions', type=int, default=5)
    parser.add_argument('--columns', type=int, default=PANEL_COLUMNS)
    parser.add_argument('--limits', type=float, nargs=2, metavar=('MIN', 'MAX'))
    parser.add_argument('--dpi', type=int, default=140)
    args = parser.parse_args()
    if args.progress_every < 1 or not math.isfinite(args.progress_seconds) or args.progress_seconds <= 0:
        parser.error('Progress interval/count must be positive and finite')
    if any(not math.isfinite(v) or v <= 0 for v in list(args.figure_size) + list(args.overview_panel_size)):
        parser.error('Figure dimensions must be finite positive numbers')
    if any(v < 1 for v in (args.columns, args.dpi, args.major_ticks, args.minor_divisions)):
        parser.error('Columns/dpi/tick counts must be positive')
    if any(not math.isfinite(v) or v < 0 for v in (args.tol, args.n20_tol)):
        parser.error('Tolerance must be finite/nonnegative')
    if args.limits and (not all(map(math.isfinite, args.limits)) or args.limits[0] >= args.limits[1]):
        parser.error('--limits needs finite MIN < MAX')
    if any(not math.isfinite(v) or v <= 0 for v in
           (args.font_size, args.line_width, args.reference_width, args.marker_size,
            args.tick_width, args.tick_length, args.minor_tick_width, args.minor_tick_length)):
        parser.error('Font, line, marker, and tick sizes must be finite positive numbers')
    GEOMETRY_TOLERANCE_ANGSTROM = args.tol
    args.root = args.root.expanduser().resolve()
    args.out = args.out.expanduser().resolve()
    args.out.mkdir(parents=True, exist_ok=True)
    if args.from_data:
        args.mode = 'plot'
    try:
        if args.mode in ('extract', 'both'):
            n20 = args.n20_root or args.root / DEFAULT_N20_DIRECTORY
            store = ExtractionRunner(CalculationLayout(args.root, n20), args.out, args.n20_tol,
                                     args.progress_every, args.progress_seconds, args.quiet_progress,
                                     args.recheck).run(args.extract_n)
        else:
            if not args.quiet_progress:
                progress_message(f'Loading saved data for plotting: {args.from_data or args.out / "energies.csv"}')
            store = EnergyStore(args.out, args.from_data)
        if args.mode in ('plot', 'both'):
            CorrelationPlotter(args).plot(store, args.plot_n)
        print(f'Energy table: {args.out / "energies.csv" if args.mode != "plot" else store.energy_path}')
        print(f'Figures and statistics: {args.out}')
        print('Extraction uses only complete, normally terminated, coordinate/method-matched samples.')
        print('R2 is 1-SSE/SST against identity; Pearson_R_squared is squared correlation. Errors use raw energies.')
    except (OSError, ValueError, KeyError, IndexError, TypeError, ImportError, sqlite3.Error) as exc:
        parser.exit(1, f'ERROR: {exc}\n')
    except KeyboardInterrupt:
        parser.exit(130, '\nStopped; completed extraction checkpoints were saved.\n')


if __name__ == '__main__':
    main()

