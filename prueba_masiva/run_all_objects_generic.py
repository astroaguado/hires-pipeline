#!/usr/bin/env python3
from __future__ import annotations

import csv
import gzip
import os
import re
import shutil
import subprocess
import sys
import traceback
from pathlib import Path

from astropy.coordinates import SkyCoord
from astropy.io import fits
import astropy.units as u

TEST_DIR = Path(__file__).resolve().parent
OUTPUTS_DIR = TEST_DIR / 'outputs_all'
LOGS_DIR = TEST_DIR / 'logs_all'
SUMMARY_CSV = TEST_DIR / 'summary_all_objects.csv'
MASTER_LOG = TEST_DIR / 'run_all_objects_generic_master.log'
RENAME_CSV = TEST_DIR / 'y_object_gaia_renames.csv'
GENERATED_DIR = TEST_DIR / 'generated_handles_all'
STAGED_DIR = TEST_DIR / 'staged_inputs_all'
INVENTORY_CSV = Path('/home/aguado/Desktop/desi/keck_2025A/HIRES_sci_9103/object_inventory_makee_science_ready.csv')
BASE_MODULE = Path('/home/aguado/Desktop/HIRES_keck_shared/hires_handle_base.py')
POSTPROCESS_MODULE = Path('/home/aguado/Desktop/HIRES_keck_shared/hires_postprocess.py')
ROOTS = [
    Path('/home/aguado/Desktop/desi/keck_2024B'),
    Path('/home/aguado/Desktop/desi/keck_2025A'),
    Path('/home/aguado/Desktop/desi/keck_2025B'),
    Path('/home/aguado/Desktop/desi/keck_2026A'),
    Path('/home/aguado/Desktop/desi/keck_2026A_bis'),
    Path('/home/aguado/Desktop/desi/keck_2026A_bis2'),
]
COORD_TOL_ARCSEC = 5.0
EXCLUDED_PREFERRED_NAMES = {'10350'}
EXCLUDED_GROUP_IDS = {'10350'}
EXPLICIT_HANDLES = [
    {
        'group_id': 'ye080',
        'preferred_name': 'ye080',
        'run_name': 'ye080',
        'class': 'science',
        'setup_suffix': 'bis2',
        'task_slug': 'ye080__ye080_bis2',
        'script': Path('/home/aguado/Desktop/desi/keck_2026A_bis2/hires_handle_ye080.py'),
    },
    {
        'group_id': 'UNKNOWN_28552',
        'preferred_name': 'UNKNOWN_28552',
        'run_name': 'UNKNOWN_28552',
        'class': 'science',
        'setup_suffix': 'bis2',
        'task_slug': 'UNKNOWN_28552__UNKNOWN_28552_bis2',
        'script': Path('/home/aguado/Desktop/desi/keck_2026A_bis2/hires_handle_UNKNOWN_28552.py'),
    },
    {
        'group_id': 'DESIRE63181_28991',
        'preferred_name': 'DESIRE63181_28991',
        'run_name': 'DESIRE63181_28991',
        'class': 'science',
        'setup_suffix': 'bis2',
        'task_slug': 'DESIRE63181_28991__DESIRE63181_28991_bis2',
        'script': Path('/home/aguado/Desktop/desi/keck_2026A_bis2/hires_handle_DESIRE63181_28991.py'),
    },
]

for path in (OUTPUTS_DIR, LOGS_DIR, GENERATED_DIR, STAGED_DIR):
    path.mkdir(parents=True, exist_ok=True)


def log_master(message: str) -> None:
    with MASTER_LOG.open('a') as fh:
        fh.write(message.rstrip() + '\n')
    print(message, flush=True)


def slugify(value: str) -> str:
    out = re.sub(r'[^A-Za-z0-9._-]+', '_', value.strip())
    return out.strip('_') or 'unnamed'


def load_rename_map():
    mapping = {}
    if RENAME_CSV.exists():
        with RENAME_CSV.open() as f:
            for row in csv.DictReader(f):
                old = (row.get('old_name') or '').strip()
                new = (row.get('new_name') or '').strip()
                if old and new:
                    mapping[old] = new
    return mapping


RENAME_MAP = load_rename_map()


def canonical_name(name: str) -> str:
    key = (name or '').strip()
    return RENAME_MAP.get(key, key)


def canonical_group_id(group_id: str, preferred_name: str) -> str:
    preferred = (preferred_name or '').strip()
    return canonical_name(preferred) if preferred in RENAME_MAP else group_id


def canonical_run_name(preferred_name: str, setup_suffix: str) -> str:
    base = canonical_name(preferred_name)
    return base if setup_suffix in {'default', 'none', 'bis2', ''} else f'{base}_{setup_suffix}'


def canonical_task_slug(preferred_name: str, setup_suffix: str) -> str:
    base = canonical_name(preferred_name)
    if (preferred_name or '').strip() in RENAME_MAP and setup_suffix == 'bis2':
        return slugify(f'{base}__{base}_{setup_suffix}')
    return slugify(f'{base}__{canonical_run_name(preferred_name, setup_suffix)}')


def canonical_output_dir_name(preferred_name: str, setup_suffix: str) -> str:
    preferred = (preferred_name or '').strip()
    return canonical_name(preferred) if preferred in RENAME_MAP else canonical_task_slug(preferred_name, setup_suffix)


def parse_coord_variants(field: str):
    coords = []
    for token in [x.strip() for x in field.split(';') if x.strip()]:
        coords.append(SkyCoord(token, unit=(u.hourangle, u.deg)))
    return coords


def split_aliases(field: str | None):
    if not field:
        return []
    return [x.strip() for x in field.split(';') if x.strip()]


def parse_header_coords(header):
    ra = header.get('RA')
    dec = header.get('DEC')
    if ra is None or dec is None:
        return None
    for unit in [(u.hourangle, u.deg), (u.deg, u.deg)]:
        try:
            return SkyCoord(ra, dec, unit=unit)
        except Exception:
            pass
    return None


def exposure_from_filename(name: str) -> str:
    parts = name.replace('.fits.gz', '').replace('.fits', '').split('_')
    if len(parts) >= 3 and parts[-2] in {'1', '2', '3'}:
        return '_'.join(parts[:-2])
    if len(parts) >= 3:
        return '_'.join(parts[:2])
    return parts[0]


def ccd_from_path(path: Path) -> str | None:
    c = path.parts[-3]
    return c if c.startswith('ccd') else None


def setup_label_from_path(path: Path) -> str:
    parts = [p.lower() for p in path.parts]
    joined = '/'.join(parts)
    if 'blue_high' in joined or '/blue/' in joined:
        return 'blue'
    if 'red_low' in joined or 'red_high' in joined or '/red/' in joined:
        return 'red'
    return 'default'


def setup_label_from_deckname(deckname: str | None) -> str:
    if not deckname:
        return 'default'
    deck = deckname.strip().upper()
    if deck.startswith('B'):
        return 'blue'
    if deck.startswith('C'):
        return 'red'
    return 'default'


def build_flux_index():
    index = {}
    for root in ROOTS:
        if not root.exists():
            continue
        for pattern in ('*_Flux.fits.gz', '*_Flux.fits'):
            for fp in root.rglob(pattern):
                s = str(fp)
                if '/fits/' not in s or '/binaryfits/' in s or '/profile/' in s:
                    continue
                exp = exposure_from_filename(fp.name)
                ccd = ccd_from_path(fp)
                if ccd is None:
                    continue
                bucket = index.setdefault(exp, {}).setdefault(ccd, [])
                if fp not in bucket:
                    bucket.append(fp)
    return index


def read_header(path: Path):
    if str(path).endswith('.gz'):
        with gzip.open(path, 'rb') as gz:
            with fits.open(gz) as hdul:
                return hdul[0].header
    with fits.open(path) as hdul:
        return hdul[0].header


def pick_candidate(candidates, row, coord_variants):
    object_field = row['object_field']
    targ_field = row['targname_field']
    object_aliases = set(split_aliases(row.get('object_aliases') or object_field))
    targ_aliases = set(split_aliases(row.get('targname_aliases') or targ_field))
    for fp in sorted(candidates):
        try:
            h = read_header(fp)
            obj = (h.get('OBJECT') or '').strip().removesuffix(' (Flux)')
            targ = (h.get('TARGNAME') or '').strip()
            c = parse_header_coords(h)
        except Exception:
            continue
        if object_field == 'object':
            if targ_aliases and targ not in targ_aliases:
                continue
        else:
            if obj not in object_aliases and targ not in targ_aliases:
                continue
        if coord_variants and c is not None:
            if min(c.separation(v).arcsec for v in coord_variants) > COORD_TOL_ARCSEC:
                continue
        return fp
    return None


def discover_groups_for_row(row, flux_index):
    coord_variants = parse_coord_variants(row['coord_variants_hmsdms'])
    wanted_exps = [x.strip() for x in row['exposures'].split(';') if x.strip()]
    grouped = {}
    for exp in wanted_exps:
        found = {}
        setup_votes = []
        for ccd, candidates in flux_index.get(exp, {}).items():
            chosen = pick_candidate(candidates, row, coord_variants)
            if chosen is None:
                continue
            try:
                h = read_header(chosen)
            except Exception:
                continue
            deckname = (h.get('DECKNAME') or '').strip()
            npix = int(h.get('NAXIS1') or 0)
            found[ccd] = {
                'flux': chosen,
                'deckname': deckname,
                'npix': npix,
            }
            setup_votes.append(setup_label_from_path(chosen))
            setup_votes.append(setup_label_from_deckname(deckname))
        if not found:
            continue
        setup = next((x for x in setup_votes if x != 'default'), 'default')
        decknames = sorted({found[ccd].get('deckname', '') for ccd in found if found[ccd].get('deckname', '')})
        deck_sig = '+'.join(decknames) if decknames else 'nodeck'
        ccd_sig = '+'.join(sorted(found))
        pix_sig = '|'.join(f"{ccd}:{found[ccd]['npix']}" for ccd in sorted(found))
        setup_key = f'{setup}__{deck_sig}__{ccd_sig}__{pix_sig}'
        grouped.setdefault(setup_key, {'label': setup, 'files': {}})
        grouped[setup_key]['files'][exp] = found
    return grouped


def shape_signature(group_files):
    sig = {}
    for exp_data in group_files.values():
        for ccd, meta in exp_data.items():
            sig.setdefault(ccd, set()).add(int(meta['npix']))
    return {ccd: next(iter(vals)) for ccd, vals in sig.items() if len(vals) == 1}


def merge_compatible_groups(grouped):
    merged = []
    for key, payload in grouped.items():
        sig = shape_signature(payload['files'])
        merged_into = False
        for item in merged:
            if payload['label'] != item['label']:
                continue
            common = set(sig) & set(item['shape_sig'])
            if not common:
                continue
            if any(sig[c] != item['shape_sig'][c] for c in common):
                continue
            item['files'].update(payload['files'])
            for ccd, npix in sig.items():
                item['shape_sig'].setdefault(ccd, npix)
            merged_into = True
            break
        if not merged_into:
            merged.append({'key': key, 'label': payload['label'], 'files': dict(payload['files']), 'shape_sig': dict(sig)})
    return {item['key']: {'label': item['label'], 'files': item['files']} for item in merged}


def normalize_setup_names(grouped):
    counters = {}
    mapping = {}
    for key, payload in grouped.items():
        label = payload['label']
        counters[label] = counters.get(label, 0) + 1
        mapping[key] = label if counters[label] == 1 else f'{label}{counters[label]}'
    return mapping


def related_product_paths(flux_path: Path):
    name = flux_path.name.replace('.fits.gz', '').replace('.fits', '')
    prefix = name.rsplit('_', 1)[0] + '_'
    siblings = []
    for candidate in flux_path.parent.iterdir():
        if candidate.name.startswith(prefix):
            siblings.append(candidate)
    return siblings


def stage_group(task_slug: str, group_files: dict) -> tuple[Path, list[str]]:
    stage_root = STAGED_DIR / task_slug
    if stage_root.exists():
        shutil.rmtree(stage_root)
    allowed = []
    linked = set()
    for exp, ccd_map in sorted(group_files.items()):
        allowed.append(exp)
        for ccd, meta in ccd_map.items():
            for src in related_product_paths(meta['flux']):
                key = str(src)
                if key in linked:
                    continue
                linked.add(key)
                dst = stage_root / 'makee' / ccd / 'fits' / src.name
                dst.parent.mkdir(parents=True, exist_ok=True)
                if dst.exists() or dst.is_symlink():
                    dst.unlink()
                dst.symlink_to(src)
    return stage_root, allowed


def build_wrapper_script(task_slug: str, label_name: str, stage_root: Path, allowed_exposures: list[str], out_dir: Path) -> Path:
    wrapper = GENERATED_DIR / f'{task_slug}.py'
    allowed_repr = ',\n        '.join(repr(x) for x in allowed_exposures)
    text = f"""#!/usr/bin/env python3
from __future__ import annotations

import importlib.util
from pathlib import Path

BASE_MODULE = Path({str(BASE_MODULE)!r})
POST_MODULE = Path({str(POSTPROCESS_MODULE)!r})

base_spec = importlib.util.spec_from_file_location('hires_handle_base', BASE_MODULE)
base = importlib.util.module_from_spec(base_spec)
assert base_spec.loader is not None
base_spec.loader.exec_module(base)

post_spec = importlib.util.spec_from_file_location('hires_postprocess', POST_MODULE)
post = importlib.util.module_from_spec(post_spec)
assert post_spec.loader is not None
post_spec.loader.exec_module(post)

OUTPUT_DIR = Path({str(out_dir)!r})
CONFIG = {{
    'base_path': {str(stage_root)!r},
    'dates': [''],
    'ccds': ['ccd1', 'ccd2', 'ccd3'],
    'target_label': {label_name!r},
    'reference_exposure': '',
    'allowed_base_exposures': {{
        {allowed_repr}
    }},
    'output_dir': str(OUTPUT_DIR),
    'rv_template_preset': 'desi_1917',
    'rv_secondary_template_preset': 'sausage',
}}


def main() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    base.main(CONFIG)
    post.main(input_dir=OUTPUT_DIR, output_dir=OUTPUT_DIR)


if __name__ == '__main__':
    main()
"""
    wrapper.write_text(text)
    wrapper.chmod(0o755)
    return wrapper


def write_summary(results):
    if not results:
        return
    tmp_csv = SUMMARY_CSV.with_suffix(SUMMARY_CSV.suffix + '.tmp')
    with tmp_csv.open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(results[0].keys()))
        writer.writeheader()
        writer.writerows(results)
    tmp_csv.replace(SUMMARY_CSV)


def run_task(task, python_cmd, clean_output_dir=True):
    out_dir = OUTPUTS_DIR / task.get('output_dir_name', task['task_slug'])
    log_file = LOGS_DIR / f"{task['task_slug']}.log"
    if clean_output_dir and out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    stage_root, allowed = stage_group(task['task_slug'], task['group_files'])
    wrapper = build_wrapper_script(task['task_slug'], task['run_name'], stage_root, allowed, out_dir)
    cmd = python_cmd + [str(wrapper)]
    with log_file.open('w') as log:
        proc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, text=True)
    n_outputs = len(list(out_dir.iterdir())) if out_dir.exists() else 0
    if proc.returncode == 0:
        status = 'ok'
        message = f"ref_exp=auto; ccds=staged; setup={task['setup_suffix']}; postprocess=on; rv=individ; mode=subprocess"
    else:
        status = 'failed'
        message = f'exit {proc.returncode}'
    return {
        'group_id': task['group_id'],
        'preferred_name': task['preferred_name'],
        'run_name': task['run_name'],
        'class': task['class'],
        'setup_suffix': task['setup_suffix'],
        'status': status,
        'message': message,
        'log_file': str(log_file),
        'output_dir': str(out_dir),
        'n_outputs': n_outputs,
    }


def run_explicit_handle(task, python_cmd, clean_output_dir=True):
    out_dir = OUTPUTS_DIR / task.get('output_dir_name', task['task_slug'])
    log_file = LOGS_DIR / f"{task['task_slug']}.log"
    if clean_output_dir and out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env['HIRES_OUTPUT_DIR'] = str(out_dir)
    cmd = python_cmd + [str(task['script'])]
    with log_file.open('w') as log:
        proc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, text=True, env=env)
    n_outputs = len(list(out_dir.iterdir())) if out_dir.exists() else 0
    if proc.returncode == 0:
        status = 'ok'
        message = f"explicit_handle; setup={task['setup_suffix']}; postprocess=wrapper; rv=individ; mode=subprocess"
    else:
        status = 'failed'
        message = f'exit {proc.returncode}'
    return {
        'group_id': task['group_id'],
        'preferred_name': task['preferred_name'],
        'run_name': task['run_name'],
        'class': task['class'],
        'setup_suffix': task['setup_suffix'],
        'status': status,
        'message': message,
        'log_file': str(log_file),
        'output_dir': str(out_dir),
        'n_outputs': n_outputs,
    }


def main():
    rows = list(csv.DictReader(INVENTORY_CSV.open()))
    flux_index = build_flux_index()
    results = []
    python_cmd = [sys.executable]
    cleared_output_dirs = set()
    SUMMARY_CSV.parent.mkdir(parents=True, exist_ok=True)
    if SUMMARY_CSV.exists():
        SUMMARY_CSV.unlink()
    if MASTER_LOG.exists():
        MASTER_LOG.unlink()
    for row in rows:
        if row['preferred_name'] in EXCLUDED_PREFERRED_NAMES or row['group_id'] in EXCLUDED_GROUP_IDS:
            log_master(f"[SKIP] {row['group_id']} ({row['preferred_name']}) | excluded special case")
            continue
        canonical_pref = canonical_name(row['preferred_name'])
        canonical_gid = canonical_group_id(row['group_id'], row['preferred_name'])
        log_master(f"[RUN] {row['group_id']} ({canonical_pref})")
        try:
            grouped = merge_compatible_groups(discover_groups_for_row(row, flux_index))
            if not grouped:
                result = {
                    'group_id': canonical_gid,
                    'preferred_name': canonical_pref,
                    'run_name': canonical_pref,
                    'class': row['class'],
                    'setup_suffix': 'none',
                    'status': 'failed',
                    'message': 'No spectra matched inventory row',
                    'log_file': '',
                    'output_dir': '',
                    'n_outputs': 0,
                }
                results.append(result)
                write_summary(results)
                log_master('      -> failed | no spectra')
                continue
            setup_names = normalize_setup_names(grouped)
            for key, payload in grouped.items():
                setup_suffix = setup_names[key]
                label_name = canonical_run_name(row['preferred_name'], setup_suffix)
                task_slug = canonical_task_slug(row['preferred_name'], setup_suffix)
                output_dir_name = canonical_output_dir_name(row['preferred_name'], setup_suffix)
                clean_output_dir = output_dir_name not in cleared_output_dirs
                task = {
                    'group_id': canonical_gid,
                    'preferred_name': canonical_pref,
                    'run_name': label_name,
                    'class': row['class'],
                    'setup_suffix': setup_suffix,
                    'task_slug': task_slug,
                    'output_dir_name': output_dir_name,
                    'group_files': payload['files'],
                }
                result = run_task(task, python_cmd, clean_output_dir=clean_output_dir)
                cleared_output_dirs.add(output_dir_name)
                results.append(result)
                write_summary(results)
                log_master(f"      -> {result['run_name']} | {result['status']} | {result['message']}")
        except Exception as exc:
            tb = traceback.format_exc(limit=20)
            result = {
                'group_id': canonical_gid,
                'preferred_name': canonical_pref,
                'run_name': canonical_pref,
                'class': row['class'],
                'setup_suffix': 'launcher_exception',
                'status': 'failed',
                'message': f'launcher exception: {exc.__class__.__name__}: {exc}',
                'log_file': '',
                'output_dir': '',
                'n_outputs': 0,
            }
            results.append(result)
            write_summary(results)
            log_master(tb)
            log_master(f"      -> {canonical_pref} | failed | launcher exception")
    for task in EXPLICIT_HANDLES:
        canonical_pref = canonical_name(task['preferred_name'])
        canonical_gid = canonical_group_id(task['group_id'], task['preferred_name'])
        setup_suffix = task['setup_suffix']
        output_dir_name = canonical_output_dir_name(task['preferred_name'], setup_suffix)
        clean_output_dir = output_dir_name not in cleared_output_dirs
        task2 = dict(task)
        task2.update({
            'group_id': canonical_gid,
            'preferred_name': canonical_pref,
            'run_name': canonical_run_name(task['preferred_name'], setup_suffix),
            'task_slug': canonical_task_slug(task['preferred_name'], setup_suffix),
            'output_dir_name': output_dir_name,
        })
        log_master(f"[RUN] {task['group_id']} ({canonical_pref}) | explicit")
        try:
            result = run_explicit_handle(task2, python_cmd, clean_output_dir=clean_output_dir)
            cleared_output_dirs.add(output_dir_name)
        except Exception as exc:
            tb = traceback.format_exc(limit=20)
            result = {
                'group_id': canonical_gid,
                'preferred_name': canonical_pref,
                'run_name': task2['run_name'],
                'class': task['class'],
                'setup_suffix': setup_suffix,
                'status': 'failed',
                'message': f'launcher exception: {exc.__class__.__name__}: {exc}',
                'log_file': '',
                'output_dir': '',
                'n_outputs': 0,
            }
            log_master(tb)
        results.append(result)
        write_summary(results)
        log_master(f"      -> {result['run_name']} | {result['status']} | {result['message']}")
    log_master(f'Summary written to: {SUMMARY_CSV}')
    n_fail = sum(r['status'] != 'ok' for r in results)
    log_master(f'Total runs: {len(results)} | failures: {n_fail}')
    return 1 if n_fail else 0


if __name__ == '__main__':
    raise SystemExit(main())
