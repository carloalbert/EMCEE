#!/usr/bin/env python3
"""Hash the consolidated repository and verify all pre-consolidation results."""
import csv
import json
from pathlib import Path
import subprocess
from audit_repository import ROOT, records, write_json


def main():
    ledger = json.loads((ROOT / 'data/consolidation_moves.json').read_text())
    mappings = sorted(ledger['paths'].items(), key=lambda item: -len(item[0]))
    def relocated(name):
        for old, new in mappings:
            try: suffix = Path(name).relative_to(old)
            except ValueError: continue
            return (Path(new) / suffix).as_posix()
        return name
    print('Hashing active and archived payloads...', flush=True)
    current = records()
    original = list(csv.DictReader((ROOT / 'legacy/outputs/repository_inventory.csv').open()))
    for entry in original:
        target = relocated(entry['path'])
        actual = current.get(target)
        expected = {'bytes': int(entry['bytes']), 'sha256': entry['sha256']}
        if actual != expected:
            raise RuntimeError(f'Original result changed or missing: {entry["path"]} -> {target}')
    # Also verify source/test backups and moves outside the old result inventory.
    for entry in ledger['files']:
        if '__pycache__' in Path(entry['destination']).parts or entry['destination'].endswith('.pyc'): continue
        actual = current.get(entry['destination'])
        expected = {'bytes': entry['bytes'], 'sha256': entry['sha256']}
        if actual != expected:
            raise RuntimeError(f'Archive copy/rename changed: {entry["destination"]}')
    tracked = set(subprocess.check_output(['git','ls-files','-z'],cwd=ROOT).decode().split('\0'))
    ignored = set(subprocess.check_output(['git','ls-files','--others','--ignored','--exclude-standard','-z'],cwd=ROOT).decode().split('\0'))
    with (ROOT/'outputs/repository_inventory.csv').open('w',newline='') as stream:
        writer=csv.writer(stream,lineterminator='\n')
        writer.writerow(['path','bytes','sha256','git_status_at_audit'])
        for name, entry in sorted(current.items()):
            status='tracked' if name in tracked else 'ignored-local-only' if name in ignored else 'untracked'
            writer.writerow([name,entry['bytes'],entry['sha256'],status])
    report={'date':'2026-10-01','pre_consolidation_results_verified':len(original),
            'archive_records':len(ledger['files']),'inventoried_files':len(current),
            'inventoried_bytes':sum(e['bytes'] for e in current.values()),
            'method':'Full SHA-256 reread of active and archived payloads; compared with pre-consolidation inventory and relocation ledger.',
            'excluded':'Python bytecode caches and macOS .DS_Store metadata; self-referential audit reports.'}
    write_json(ROOT/'outputs/consolidation_verification.json',report)
    print(json.dumps(report,indent=2),flush=True)


if __name__=='__main__': main()
