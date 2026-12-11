#!/usr/bin/env python3
"""Copy the acetone inputs/outputs, plotting data and tools into digital_discovery.

Copying and extraction need Python 3.9+ only. Sources are never moved or deleted.
The archive is verified with SHA-256. Use --verify-only without the source tree.
"""
import argparse
import csv
import json
import os
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

from extract_dd import Layout, atomic_text, resolve_reference, sha256, size_selection, table, xyz_reference

DEFAULT_SOURCE = Path('/cluster/home/chaton/project_many_body/acetone_nbody_3_to_18')
RAW_EXTENSIONS = {'.inp', '.out', '.xyz', '.pdb'}
MANIFEST_FIELDS = ['archive_path', 'source_path', 'category', 'bytes', 'sha256', 'source_mtime_ns']
PLOT_INPUTS = [
    'formation_energies_kcal_mol.csv',
    'acetone-dimer_cluster_sums.dat',
    'summed_pycharmm_formation_energy.dat',
    'review_summed_pycharmm_formation_energy.dat',
]


def walk_files(folder, ancestors=()):
    """Materialize linked files/directories; refuse directory-link cycles."""
    resolved = folder.resolve()
    if resolved in ancestors:
        raise ValueError('Directory-link cycle: ' + str(folder))
    for path in sorted(folder.iterdir()):
        if path.is_dir():
            yield from walk_files(path, ancestors + (resolved,))
        elif path.is_file() and path.suffix.lower() in RAW_EXTENSIONS and not path.name.startswith(('slurm-', 'resume_')):
            yield path


def inventory(source, n20_root, sizes):
    layout = Layout(source, n20_root)
    files, counts = [], []
    for n in sizes:
        samples = layout.samples(n)
        counts.append(dict(n=n, samples=len(samples), state='AVAILABLE' if samples else ('NOT_IN_SOURCE' if n == 19 else 'MISSING')))
        for sample in samples:
            destination = Path('n%02d' % n) / sample.name
            for path in sorted(sample.iterdir()):
                keep = path.is_file() and (path.name == 'metadata.json' or path.suffix.lower() in {'.xyz', '.pdb'} or (path.stem == 'geometry' and path.suffix.lower() in {'.inp', '.out'}))
                if keep:
                    files.append((path, destination / path.name, 'raw'))
            for name in ('cluster', 'monomers', 'dimer', 'dimers'):
                folder = sample / name
                if folder.is_dir():
                    for path in walk_files(folder):
                        files.append((path, destination / path.relative_to(sample), 'raw'))
    return files, counts


def locate_plot_inputs(source, plot_source, rhs_dir):
    result, missing = [], []
    for name in PLOT_INPUTS:
        candidate = rhs_dir / name
        if candidate.is_file():
            result.append((candidate, Path('data') / name, 'original_plot_input'))
        else:
            missing.append(str(candidate))
    roots = list(dict.fromkeys([plot_source.parent, plot_source.parent.parent, source]))
    for name in ('hf_paircorr_data/cluster_interactions.dat', 'n20_energy_extraction/n20_energy_summary.csv'):
        candidates = [root / name for root in roots]
        found = next((path for path in candidates if path.is_file()), None)
        if found:
            result.append((found, Path('data') / name, 'original_plot_input'))
        else:
            missing.append(name + ' (searched ' + ', '.join(map(str, roots)) + ')')
    return result, missing


class Archive:
    def __init__(self, destination, resume=False):
        self.destination, self.resume = destination, resume
        self.rows = {}
        self.source_to_archive = {}
        self.copied = self.reused = 0

    def save_manifest(self):
        table(self.destination / 'manifest.csv', [self.rows[k] for k in sorted(self.rows)], MANIFEST_FIELDS)

    def record(self, path, category, source=None):
        relative = path.relative_to(self.destination).as_posix()
        self.rows[relative] = dict(archive_path=relative, source_path=str(source) if source else '', category=category,
                                   bytes=path.stat().st_size, sha256=sha256(path), source_mtime_ns=source.stat().st_mtime_ns if source else '')

    def copy(self, source, relative, category):
        source = Path(source)
        relative = Path(relative)
        target = self.destination / relative
        if target.resolve() == source.resolve():
            raise ValueError('Source equals destination: ' + str(source))
        target.parent.mkdir(parents=True, exist_ok=True)
        before = source.stat()
        if target.exists():
            if not self.resume or not target.is_file() or sha256(source) != sha256(target):
                raise ValueError('Existing archive file differs; refusing overwrite: ' + str(target))
            self.reused += 1
        else:
            partial = target.with_name('.' + target.name + '.copying')
            try:
                shutil.copy2(source, partial)
                source_digest = sha256(source)
                if source_digest != sha256(partial):
                    raise ValueError('Source/copy checksum mismatch: ' + str(source))
                after = source.stat()
                if (before.st_size, before.st_mtime_ns, before.st_ctime_ns) != (after.st_size, after.st_mtime_ns, after.st_ctime_ns):
                    raise ValueError('Source changed while being copied: ' + str(source))
                os.replace(partial, target)
            finally:
                if partial.exists():
                    partial.unlink()
            self.copied += 1
        self.record(target, category, source)
        self.source_to_archive[str(source.resolve())] = relative.as_posix()
        total = self.copied + self.reused
        if total == 1 or total % 100 == 0:
            print('Copied/verified %d files (new=%d existing=%d): %s' % (total, self.copied, self.reused, relative), flush=True)
            self.save_manifest()

    def coordinate_dependencies(self, raw_files):
        coordinate_map = {}
        errors = []
        for source, relative, _ in raw_files:
            if source.suffix.lower() != '.inp':
                continue
            try:
                reference = xyz_reference(source)
                if reference is None:
                    continue
                coordinate = resolve_reference(source, reference)
                key = str(coordinate.resolve())
                if key not in self.source_to_archive:
                    import hashlib
                    tag = hashlib.sha256(key.encode()).hexdigest()[:16]
                    dest = Path('support/coordinates') / (tag + '_' + coordinate.name)
                    self.copy(coordinate, dest, 'input_coordinate_dependency')
                coordinate_map[relative.as_posix()] = self.source_to_archive[key]
            except (OSError, ValueError, IndexError) as exc:
                errors.append(dict(input=str(source), reason=str(exc)))
        index = self.destination / 'coordinate_map.json'
        atomic_text(index, json.dumps(coordinate_map, indent=2, sort_keys=True) + '\n')
        self.record(index, 'portable_coordinate_index')
        return errors


def verify(destination, require_complete=True):
    manifest = destination / 'manifest.csv'
    if not manifest.is_file():
        raise ValueError('Missing archive manifest: ' + str(manifest))
    with manifest.open(newline='') as stream:
        rows = list(csv.DictReader(stream))
    failures = []
    seen = set()
    for index, row in enumerate(rows, 1):
        relative = row['archive_path']
        path = (destination / relative).resolve()
        if relative in seen or not path.is_relative_to(destination):
            failures.append(relative + ': duplicate or outside-archive path')
        elif not path.is_file() or path.stat().st_size != int(row['bytes']) or sha256(path) != row['sha256']:
            failures.append(relative + ': missing file, size difference or checksum difference')
        seen.add(relative)
        if index == 1 or index % 100 == 0 or index == len(rows):
            print('Verification: %d/%d files' % (index, len(rows)), flush=True)
    for message in failures[:30]:
        print('FAILED: ' + message, flush=True)
    report_path = destination / 'archive_report.json'
    report = json.loads(report_path.read_text()) if report_path.is_file() else {}
    complete = report.get('archive_complete', False)
    print('Checksum verification: %s (%d files, %d errors)' % ('PASS' if rows and not failures else 'FAIL', len(rows), len(failures)), flush=True)
    if require_complete and not complete:
        print('Archive preparation was not marked complete. Check archive_report.json and extraction reports.', flush=True)
    return bool(rows) and not failures and (complete or not require_complete)


def run_logged(command, log):
    print('Running: ' + ' '.join(map(str, command)), flush=True)
    with log.open('w') as stream:
        process = subprocess.Popen([str(v) for v in command], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1)
        try:
            for line in process.stdout:
                print(line, end='', flush=True)
                stream.write(line)
                stream.flush()
            return process.wait()
        except BaseException:
            process.terminate()
            process.wait()
            raise


def archive_readme(report):
    return '''# Digital Discovery acetone archive

Raw calculations are in n03 through n20, with their sample/cluster names.
Only cluster, monomer and dimer calculations were selected: .inp, .out and
supporting .xyz/.pdb coordinates plus sample metadata. Trimer/tetramer jobs,
wavefunctions, scratch files and SLURM logs were excluded.
Source input/output bytes are preserved. coordinate_map.json resolves external
XYZ dependencies inside this archive without editing original inputs.

data/ contains the six original plotting inputs and dd_final.py, based on
markus_dd_2.py. data/source_scripts/ retains available original analysis scripts.
Fresh extraction results are separate in data/reextracted/.

From the archive directory:

    python3 data/prepare_digital_discovery.py --verify-only --dest .
    python3 data/dd_final.py --no-show
    python3 data/dd_final.py --reextracted --no-show
    python3 data/extract_dd.py --root . --out data/reextracted

Extraction and verification use Python 3.9+ and the standard library.
Plotting also needs numpy, pandas and matplotlib. The original visual settings
are retained; figure outputs go to data/figures/.

No n19 observations are invented. If n19/sample_* exists it is included;
otherwise its absence is recorded. A sample enters a regenerated table only
after its full cluster, all monomers and all n(n-1)/2 dimers pass validation.
For collected n20 data, all 19 local copies per monomer must agree in energy.
Existing flat or single nested monomer jobs are supported as well.

All regenerated values use frozen monomers at their cluster geometries.
The legacy n20 column names contain "formation" for plotting compatibility;
these are interaction energies without isolated-monomer relaxation terms.

manifest.csv records SHA-256 hashes, sizes and source paths. Verification does
not need the source tree. It verifies the archived files in the manifest, not
unlisted new figures or logs. Regenerating tables after moving the archive can
change recorded provenance paths; this intentionally changes those checksums.

Preparation summary: %s
Missing original plot inputs: %s
Extraction exit status: %s
See archive_report.json, copy/extraction logs and data/reextracted/failed_samples.csv.
''' % ('COMPLETE' if report['archive_complete'] else 'INCOMPLETE', report['missing_plot_inputs'], report['extraction_exit_code'])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, default=DEFAULT_SOURCE)
    parser.add_argument('--dest', type=Path, help='Default: SOURCE.parent/digital_discovery')
    parser.add_argument('--n20-root', type=Path, help='Override original collected_20_clusters')
    parser.add_argument('--rhs-dir', type=Path, help='Folder containing the four RHS plotting inputs; default SOURCE/n03/dimer')
    parser.add_argument('--sizes', type=size_selection, default='3-20')
    parser.add_argument('--resume', action='store_true', help='Reuse identical files; refuse changed archive files')
    parser.add_argument('--dry-run', action='store_true', help='Print inventory without creating the archive')
    parser.add_argument('--copy-only', action='store_true', help='Copy and checksum; defer fresh extraction')
    parser.add_argument('--plot', action='store_true', help='Also generate figures from both original and reextracted inputs')
    parser.add_argument('--verify-only', action='store_true', help='Verify archive without reading original files')
    args = parser.parse_args()
    source = args.source.expanduser().resolve()
    destination = args.dest.expanduser().resolve() if args.dest else source.parent / 'digital_discovery'
    if args.verify_only:
        try:
            return 0 if verify(destination) else 1
        except (OSError, ValueError, KeyError) as exc:
            parser.exit(1, 'ERROR: %s\n' % exc)
    if not source.is_dir() or destination.is_relative_to(source):
        parser.error('Source must exist, and destination must be outside the source calculation tree')
    if destination.exists() and any(destination.iterdir()) and not args.resume:
        parser.error('Destination is nonempty; use --resume to reuse matching files, or choose another --dest')
    plot_source = source / 'n03/dimer/markus_dd_2.py'
    rhs_dir = args.rhs_dir.expanduser().resolve() if args.rhs_dir else plot_source.parent
    try:
        raw_files, size_counts = inventory(source, args.n20_root, args.sizes)
        plot_files, missing_plot = locate_plot_inputs(source, plot_source, rhs_dir)
    except (OSError, ValueError) as exc:
        parser.exit(1, 'ERROR during inventory: %s\n' % exc)
    print('Source: ' + str(source), flush=True)
    print('Destination: ' + str(destination), flush=True)
    for row in size_counts:
        print('n=%d: %d samples (%s)' % (row['n'], row['samples'], row['state']), flush=True)
    print('Selected raw files: %d; original plotting inputs: %d/6' % (len(raw_files), len(plot_files)), flush=True)
    for path in missing_plot:
        print('Missing original plot input: ' + path, flush=True)
    if args.dry_run:
        print('Dry run complete. No archive created.', flush=True)
        return 0
    destination.mkdir(parents=True, exist_ok=True)
    archive = Archive(destination, args.resume)
    report = dict(created_utc=datetime.now(timezone.utc).isoformat(), source=str(source), destination=str(destination),
                  sizes=size_counts, missing_plot_inputs=missing_plot, coordinate_errors=[], extraction_exit_code=None,
                  plot_exit_codes=[], archive_complete=False, copied=0, reused=0, error='')
    exit_code = 1
    try:
        for path, relative, category in raw_files + plot_files:
            archive.copy(path, relative, category)
        report['coordinate_errors'] = archive.coordinate_dependencies(raw_files)
        tools = Path(__file__).resolve().parent
        for name in ('prepare_digital_discovery.py', 'extract_dd.py', 'dd_final.py', 'README.md'):
            archive.copy(tools / name, Path('data') / name, 'archive_tool')
        for relative in ('n03/extract.py', 'plot_trimer.py', 'n03/dimer/markus_dd.py', 'n03/dimer/markus_dd_2.py'):
            path = source / relative
            if path.is_file():
                archive.copy(path, Path('data/source_scripts') / path.name, 'original_analysis_script')
        data = destination / 'data'
        if not args.copy_only:
            command = [sys.executable, data / 'extract_dd.py', '--root', destination, '--out', data / 'reextracted', '--sizes', ','.join(map(str, args.sizes))]
            report['extraction_exit_code'] = run_logged(command, destination / 'extraction.log')
            for path in sorted((data / 'reextracted').rglob('*')):
                if path.is_file() and not path.name.startswith('.'):
                    archive.record(path, 'regenerated_analysis_data')
        if args.plot:
            report['plot_exit_codes'].append(run_logged([sys.executable, data / 'dd_final.py', '--no-show'], destination / 'plot_original.log'))
            if not args.copy_only:
                report['plot_exit_codes'].append(run_logged([sys.executable, data / 'dd_final.py', '--reextracted', '--no-show'], destination / 'plot_reextracted.log'))
        archive.save_manifest()
        checksum_ok = verify(destination, require_complete=False)
        missing_sizes = [r['n'] for r in size_counts if r['state'] == 'MISSING']
        report['archive_complete'] = bool(raw_files) and checksum_ok and not missing_plot and not report['coordinate_errors'] and not missing_sizes and report['extraction_exit_code'] == 0 and not any(report['plot_exit_codes'])
        report['copy_verified'] = checksum_ok
        report['copy_only'] = args.copy_only
        exit_code = 0 if report['archive_complete'] else 1
    except (OSError, ValueError, KeyError, IndexError) as exc:
        report['error'] = str(exc)
        print('ERROR: ' + str(exc), flush=True)
    except KeyboardInterrupt:
        report['error'] = 'Interrupted. Resume copying with --resume.'
        exit_code = 130
    finally:
        report['copied'], report['reused'] = archive.copied, archive.reused
        archive.save_manifest()
        atomic_text(destination / 'archive_report.json', json.dumps(report, indent=2) + '\n')
        atomic_text(destination / 'README.md', archive_readme(report))
    print('Archive: ' + str(destination), flush=True)
    print('Preparation: ' + ('COMPLETE' if report['archive_complete'] else 'INCOMPLETE; inspect archive_report.json'), flush=True)
    return exit_code


if __name__ == '__main__':
    raise SystemExit(main())
