#!/usr/bin/env python3
"""Commit and push the Digital Discovery archive in bounded batches.

Run in the initialized digital_discovery Git repository:
    python3 push_dd_batches.py --batch-mib 500 --include-ignored

Requires Python 3.9+ and Git with --pathspec-from-file support (Git 2.25+).
Uses normal Git and your existing authentication. No Git LFS setup is needed.
Stops on failures; rerun the same command to resume. Never force-pushes, resets,
deletes source files, or changes the remote URL. Temporary path lists are kept
outside the repository. Existing local commits/staged files are checked before
resuming. New/changed archive files are included; tracked deletions are refused.
"""
import argparse
import os
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path

MIB = 1024 * 1024
FILE_LIMIT = 100 * MIB


class Uploader:
    def __init__(self, args):
        self.args = args
        self.root = args.root.expanduser().resolve()
        self.limit = args.batch_mib * MIB
        self.last_push = None
        self.pushed = 0

    def git(self, *args, capture=True, check=True, data=None):
        process = subprocess.run(['git', '-C', str(self.root), *map(str, args)],
                                 input=data, stdout=subprocess.PIPE if capture else None)
        if check and process.returncode:
            raise RuntimeError('Git command failed: git ' + ' '.join(map(str, args[:3])))
        return process.stdout if check else process

    def paths(self, *args):
        return [os.fsdecode(p) for p in self.git(*args).split(b'\0') if p]

    def has_head(self):
        return self.git('rev-parse', '--verify', '--quiet', 'HEAD', check=False).returncode == 0

    def ignored(self):
        return self.paths('ls-files', '--others', '--ignored', '--exclude-standard', '-z')

    def pending(self):
        paths = set(self.paths('ls-files', '--others', '--exclude-standard', '-z'))
        paths.update(self.paths('diff', '--name-only', '--no-renames', '--diff-filter=ACMRT', '-z'))
        if self.args.include_ignored:
            paths.update(self.ignored())
        def order(path):
            first = path.split('/', 1)[0]
            priority = 0 if first == 'data' else 1 if '/' not in path else 2
            return priority, path
        return sorted(paths, key=order)

    def snapshot(self, relative):
        path = self.root / relative
        stat = path.lstat()
        if path.is_symlink():
            size = len(os.fsencode(os.readlink(path)))
        elif path.is_file():
            size = stat.st_size
        else:
            raise RuntimeError('Expected a file; nested repositories/submodules are unsupported: ' + relative)
        if size > FILE_LIMIT:
            raise RuntimeError('File exceeds the regular GitHub 100 MiB limit: ' + relative)
        if size > self.limit:
            raise RuntimeError('Increase --batch-mib to fit this file: ' + relative)
        return size, stat.st_mtime_ns, stat.st_ctime_ns, stat.st_ino

    def batches(self, paths):
        batch, total = [], 0
        for relative in paths:
            size = self.snapshot(relative)[0]
            if batch and (total + size > self.limit or len(batch) >= self.args.max_files):
                yield batch, total
                batch, total = [], 0
            batch.append(relative)
            total += size
        if batch:
            yield batch, total

    def raw_blob_bytes(self, raw):
        """Sum new blob lengths from raw Git diff records (before compression)."""
        parts = raw.split(b'\0')
        objects = set()
        for i in range(0, len(parts) - 1, 2):
            header = parts[i]
            if not header:
                continue
            fields = header.split()
            if len(fields) != 5 or not fields[0].startswith(b':'):
                raise RuntimeError('Unexpected Git raw-diff format')
            if fields[1] == b'160000':
                raise RuntimeError('Submodule changes are unsupported by this archive uploader')
            if fields[4].startswith(b'D'):
                raise RuntimeError('Refusing to upload tracked deletions from the archive')
            if fields[3].strip(b'0'):
                objects.add(fields[3])
        if not objects:
            return 0
        response = self.git('cat-file', '--batch-check', data=b'\n'.join(sorted(objects)) + b'\n')
        total = 0
        for line in response.splitlines():
            fields = line.split()
            if len(fields) != 3 or fields[1] != b'blob':
                raise RuntimeError('Cannot inspect staged/committed Git object sizes')
            size = int(fields[2])
            if size > FILE_LIMIT:
                raise RuntimeError('A staged/local commit contains a blob above 100 MiB')
            total += size
        return total

    def staged_size(self):
        return self.raw_blob_bytes(self.git('diff', '--cached', '--raw', '--no-abbrev', '--no-renames', '-z'))

    def staged_changes(self):
        result = self.git('diff', '--cached', '--quiet', check=False)
        if result.returncode not in (0, 1):
            raise RuntimeError('Cannot inspect the staging area')
        return result.returncode == 1

    def push(self, commit):
        if self.last_push is not None:
            delay = self.args.push_interval - (time.monotonic() - self.last_push)
            if delay > 0:
                time.sleep(delay)
        self.last_push = time.monotonic()
        print('Pushing commit ' + commit[:12] + ' ...', flush=True)
        self.git('push', self.args.remote, commit + ':refs/heads/' + self.args.branch, capture=False)
        self.pushed += 1

    def remote_head(self):
        output = self.git('ls-remote', '--heads', self.args.remote, 'refs/heads/' + self.args.branch).splitlines()
        if len(output) > 1:
            raise RuntimeError('Ambiguous remote branch')
        return output[0].split()[0].decode() if output else None

    def resume_commits(self):
        remote = self.remote_head()
        if remote:
            if not self.has_head():
                raise RuntimeError('The remote branch is nonempty but the local repository has no matching history; clone it first')
            self.git('fetch', '--no-tags', self.args.remote, self.args.branch, capture=False)
            result = self.git('merge-base', '--is-ancestor', remote, 'HEAD', check=False)
            if result.returncode:
                raise RuntimeError('Remote/local histories diverge; refusing to overwrite the remote branch')
        if not self.has_head():
            return
        revision = remote + '..HEAD' if remote else 'HEAD'
        if self.git('rev-list', '--merges', revision).strip():
            raise RuntimeError('Pending merge commits require manual review; this uploader resumes linear archive history only')
        commits = self.git('rev-list', '--reverse', '--first-parent', revision).decode().splitlines()
        for commit in commits:
            size = self.raw_blob_bytes(self.git('diff-tree', '--root', '--raw', '--no-abbrev', '--no-commit-id', '--no-renames', '-r', '-z', commit))
            if size > self.limit:
                raise RuntimeError('An existing unpushed commit exceeds the selected batch size; it needs splitting before upload: ' + commit[:12])
            print('Resuming existing local commit (%0.1f MiB before compression)' % (size / MIB), flush=True)
            self.push(commit)

    def commit_and_push(self, message):
        if not self.staged_changes():
            return False
        size = self.staged_size()
        if size > self.limit:
            raise RuntimeError('Staged changes exceed the selected batch size. No commit was created; unstage/split them before retrying')
        self.git('commit', '--quiet', '-m', message, capture=False)
        commit = self.git('rev-parse', 'HEAD').decode().strip()
        self.push(commit)
        return True

    def stage(self, paths):
        snapshots = {path: self.snapshot(path) for path in paths}
        with tempfile.TemporaryDirectory(prefix='dd_git_paths_') as temporary:
            pathspec = Path(temporary) / 'paths.nul'
            pathspec.write_bytes(b''.join(os.fsencode(path) + b'\0' for path in paths))
            arguments = ['--literal-pathspecs', 'add']
            if self.args.include_ignored:
                arguments.append('--force')  # Force-add only listed ignored files; never force-push.
            arguments.extend(['--pathspec-from-file=' + str(pathspec), '--pathspec-file-nul'])
            self.git(*arguments, capture=False)
        changed = [path for path in paths if self.snapshot(path) != snapshots[path]]
        if changed:
            raise RuntimeError('Files changed while being staged; stop any writers and rerun: ' + ', '.join(changed[:5]))

    def run(self):
        toplevel = Path(os.fsdecode(self.git('rev-parse', '--show-toplevel').strip())).resolve()
        if toplevel != self.root:
            raise RuntimeError('Run at the repository root, or pass --root ' + str(toplevel))
        branch = self.git('symbolic-ref', '--quiet', '--short', 'HEAD').decode().strip()
        if branch != self.args.branch:
            raise RuntimeError('Current branch is %s; expected %s' % (branch, self.args.branch))
        self.git('remote', 'get-url', self.args.remote)  # Verify configured remote without printing credentials.
        version = self.git('--version').decode()
        match = re.search(r'(\d+)\.(\d+)', version)
        if not match or tuple(map(int, match.groups())) < (2, 25):
            raise RuntimeError('Git 2.25 or newer is required for safe NUL-delimited path batches')
        if self.paths('diff', '--name-only', '--diff-filter=U', '-z'):
            raise RuntimeError('Resolve unmerged files before uploading')
        if self.paths('ls-files', '--deleted', '-z') or self.paths('diff', '--cached', '--name-only', '--diff-filter=D', '-z'):
            raise RuntimeError('Tracked files are missing/deleted. This uploader does not propagate archive deletions')
        ignored = self.ignored()
        if ignored and not self.args.include_ignored:
            raise RuntimeError('%d ignored files would be omitted. To archive them too, rerun with --include-ignored. Examples: %s' % (len(ignored), ', '.join(ignored[:5])))
        paths = self.pending()
        batches = list(self.batches(paths))
        staged = self.staged_size() if self.staged_changes() else 0
        if staged > self.limit:
            raise RuntimeError('Existing staged data exceed --batch-mib; unstage/split those changes first')
        total = sum(size for _, size in batches)
        print('Repository: ' + str(self.root), flush=True)
        print('Pending worktree files: %d; logical size: %.2f GiB; batches: %d' % (len(paths), total / (1024 ** 3), len(batches)), flush=True)
        print('Batch bounds: %d MiB before Git compression, at most %d files' % (self.args.batch_mib, self.args.max_files), flush=True)
        if ignored:
            print('Including %d files matched by Git ignore rules.' % len(ignored), flush=True)
        if self.args.dry_run:
            print('Dry run: no files staged, no commits created, and no network operations.', flush=True)
            return 0
        self.git('var', 'GIT_AUTHOR_IDENT')
        self.git('var', 'GIT_COMMITTER_IDENT')
        self.resume_commits()
        if self.staged_changes():
            self.commit_and_push('Archive Digital Discovery: resume staged batch')
        # Recalculate after resolving interrupted staging/commits.
        batches = list(self.batches(self.pending()))
        for index, (batch, size) in enumerate(batches, 1):
            print('\nBatch %d/%d: %d files, %.1f MiB before compression' % (index, len(batches), len(batch), size / MIB), flush=True)
            self.stage(batch)
            self.commit_and_push('Archive Digital Discovery: batch %d (%d files)' % (index, len(batch)))
        if self.pending() or self.staged_changes():
            raise RuntimeError('Archive files changed during upload. Rerun to upload the remaining changes')
        if not self.has_head():
            raise RuntimeError('No archive files or commits found')
        local = self.git('rev-parse', 'HEAD').decode().strip()
        if self.remote_head() != local:
            raise RuntimeError('Remote branch does not match local HEAD; rerun to complete the upload')
        # The default origin fetch specification updates its tracking ref on push.
        self.git('branch', '--set-upstream-to=' + self.args.remote + '/' + self.args.branch, self.args.branch, capture=False)
        tracked = self.paths('ls-files', '-z')
        print('\nUPLOAD COMPLETE: %d tracked paths; remote %s matches local %s.' % (len(tracked), self.args.branch, local[:12]), flush=True)
        print('Pushes performed in this run: %d' % self.pushed, flush=True)
        print('Local Git object storage:', flush=True)
        self.git('count-objects', '-vH', capture=False)
        return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--root', type=Path, default=Path('.'))
    parser.add_argument('--remote', default='origin')
    parser.add_argument('--branch', default='main')
    parser.add_argument('--batch-mib', type=int, default=500, help='Raw file bytes per batch; default 500, maximum 1000')
    parser.add_argument('--max-files', type=int, default=5000)
    parser.add_argument('--push-interval', type=float, default=11, help='Minimum seconds between push starts; default 11')
    parser.add_argument('--include-ignored', action='store_true', help='Explicitly include archive files matched by Git ignore rules')
    parser.add_argument('--dry-run', action='store_true')
    args = parser.parse_args()
    if not 1 <= args.batch_mib <= 1000 or args.max_files < 1 or not 0 <= args.push_interval <= 60:
        parser.error('Batch size must be 1..1000 MiB; max-files positive; push interval 0..60 seconds')
    try:
        return Uploader(args).run()
    except (OSError, RuntimeError, subprocess.SubprocessError) as exc:
        print('\nSTOPPED: ' + str(exc), file=sys.stderr, flush=True)
        print('No force-push or reset was performed. Fix the reported issue and rerun the same command to resume.', file=sys.stderr, flush=True)
        return 1
    except KeyboardInterrupt:
        print('\nInterrupted. Rerun the same command to resume pending batches.', file=sys.stderr, flush=True)
        return 130


if __name__ == '__main__':
    raise SystemExit(main())

