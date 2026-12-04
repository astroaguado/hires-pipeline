#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import os
import subprocess
import sys
from pathlib import Path

SHARED_ROOT = Path('/home/aguado/Desktop/HIRES_keck_shared')
TEST_DIR = SHARED_ROOT / 'prueba_masiva_todas_las_noches'
OUTPUTS_DIR = TEST_DIR / 'outputs_all'
LOGS_DIR = TEST_DIR / 'logs'
MANIFEST = TEST_DIR / 'manifest_all_nights.csv'
SUMMARY = TEST_DIR / 'summary_all_nights.csv'

TASKS = [
    {'campaign': '2024B', 'label': '50860_1', 'script': '', 'status': 'pending', 'reason': 'No hires_handle wrapper yet; only tar/raw trees exist'},

    {'campaign': '2025A', 'label': '77600', 'script': '/home/aguado/Desktop/desi/keck_2025A/hires_handle_77600.py', 'status': 'active', 'reason': ''},
    {'campaign': '2025A', 'label': '9103', 'script': '/home/aguado/Desktop/desi/keck_2025A/hires_handle_9103.py', 'status': 'active', 'reason': ''},
    {'campaign': '2025A', 'label': 'J0815_4729', 'script': '/home/aguado/Desktop/desi/keck_2025A/hires_handle_J0815_4729.py', 'status': 'active', 'reason': ''},

    {'campaign': '2026A', 'label': '05600', 'script': '/home/aguado/Desktop/desi/keck_2026A/hires_handle_05600.py', 'status': 'active', 'reason': ''},
    {'campaign': '2026A', 'label': '47925', 'script': '/home/aguado/Desktop/desi/keck_2026A/hires_handle_47925.py', 'status': 'active', 'reason': ''},
    {'campaign': '2026A', 'label': 'ye_61952', 'script': '/home/aguado/Desktop/desi/keck_2026A/hires_handle_ye_61952.py', 'status': 'active', 'reason': ''},
    {'campaign': '2026A', 'label': '10350', 'script': '/home/aguado/Desktop/desi/keck_2026A/hires_handle_10350.py', 'status': 'excluded', 'reason': 'Special binning workflow handled separately'},

    {'campaign': '2026A_bis', 'label': 'ye568', 'script': '/home/aguado/Desktop/desi/keck_2026A_bis/hires_handle_ye568.py', 'status': 'active', 'reason': ''},

    {'campaign': '2026A_bis2', 'label': 'ye080', 'script': '/home/aguado/Desktop/desi/keck_2026A_bis2/hires_handle_ye080.py', 'status': 'active', 'reason': ''},
    {'campaign': '2026A_bis2', 'label': 'UNKNOWN_28552', 'script': '/home/aguado/Desktop/desi/keck_2026A_bis2/hires_handle_UNKNOWN_28552.py', 'status': 'active', 'reason': ''},
    {'campaign': '2026A_bis2', 'label': 'DESIRE63181_28991', 'script': '/home/aguado/Desktop/desi/keck_2026A_bis2/hires_handle_DESIRE63181_28991.py', 'status': 'active', 'reason': ''},
    {'campaign': '2026A_bis2', 'label': '10350_20260623', 'script': '/home/aguado/Desktop/desi/keck_2026A_bis2/hires_handle_10350_20260623.py', 'status': 'excluded', 'reason': 'Special 10350 case handled separately'},
]


def slugify(value: str) -> str:
    import re
    out = re.sub(r'[^A-Za-z0-9._-]+', '_', value.strip())
    return out.strip('_') or 'unnamed'


def write_manifest() -> None:
    TEST_DIR.mkdir(parents=True, exist_ok=True)
    with MANIFEST.open('w', newline='') as fh:
        writer = csv.DictWriter(fh, fieldnames=['campaign', 'label', 'status', 'script', 'reason'])
        writer.writeheader()
        writer.writerows(TASKS)


def run_task(task: dict, python_cmd: list[str], dry_run: bool) -> tuple[str, int, str]:
    label = task['label']
    slug = slugify(f"{task['campaign']}__{label}")
    out_dir = OUTPUTS_DIR / slug
    log_file = LOGS_DIR / f'{slug}.log'
    cmd = python_cmd + [task['script']]
    env = os.environ.copy()
    env['HIRES_OUTPUT_DIR'] = str(out_dir)
    print(f"[RUN] {task['campaign']} :: {label}")
    print('      script:', task['script'])
    print('      output:', out_dir)
    print('      log   :', log_file)
    if dry_run:
        return label, 0, 'dry_run'
    out_dir.mkdir(parents=True, exist_ok=True)
    with log_file.open('w') as log:
        proc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, text=True, env=env)
    return label, proc.returncode, 'ok' if proc.returncode == 0 else 'failed'


def write_summary(rows: list[dict]) -> None:
    with SUMMARY.open('w', newline='') as fh:
        writer = csv.DictWriter(fh, fieldnames=['campaign', 'label', 'status', 'exit_code', 'reason'])
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    parser = argparse.ArgumentParser(description='Mass launcher for all nights, excluding special 10350 cases.')
    parser.add_argument('--dry-run', action='store_true', help='Only print commands and write manifest/summary.')
    args = parser.parse_args()

    TEST_DIR.mkdir(parents=True, exist_ok=True)
    OUTPUTS_DIR.mkdir(parents=True, exist_ok=True)
    LOGS_DIR.mkdir(parents=True, exist_ok=True)
    write_manifest()

    python_cmd = [sys.executable]
    summary_rows = []
    failures = []
    for task in TASKS:
        if task['status'] != 'active':
            summary_rows.append({
                'campaign': task['campaign'],
                'label': task['label'],
                'status': task['status'],
                'exit_code': '',
                'reason': task['reason'],
            })
            continue
        label, code, status = run_task(task, python_cmd, args.dry_run)
        summary_rows.append({
            'campaign': task['campaign'],
            'label': label,
            'status': status,
            'exit_code': code,
            'reason': task['reason'],
        })
        if code != 0:
            failures.append((task['campaign'], label, code))

    write_summary(summary_rows)
    print(f'Manifest: {MANIFEST}')
    print(f'Summary : {SUMMARY}')
    active = sum(1 for t in TASKS if t['status'] == 'active')
    pending = sum(1 for t in TASKS if t['status'] == 'pending')
    excluded = sum(1 for t in TASKS if t['status'] == 'excluded')
    print(f'Active tasks: {active} | Pending: {pending} | Excluded: {excluded}')
    if failures:
        print('Failures:')
        for camp, label, code in failures:
            print(f'  {camp} :: {label} -> exit {code}')
        return 1
    print('Launcher completed.')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
