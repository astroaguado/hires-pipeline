#!/usr/bin/env python3
from __future__ import annotations

import argparse
import importlib.util
import json
import os
import shutil
import subprocess
import sys
from dataclasses import asdict, dataclass
from pathlib import Path
import time

import numpy as np
from scipy.ndimage import gaussian_filter1d

from hires_synple_catalog import (
    SynpleCatalogRow,
    load_catalog_rows,
    load_fallback_catalog_rows,
    resolve_object_coordinates,
    resolve_row,
)

SYNPLE_DIR = Path('/home/aguado/Desktop/desi/desi_candidates/synple')
if str(SYNPLE_DIR) not in sys.path:
    sys.path.insert(0, str(SYNPLE_DIR))

from synple import mpsyn  # noqa: E402

MKK_BIN = Path('/home/aguado/mkk-atlas9-main/perl/mkk')
DEFAULT_KURUCZ = Path('/home/aguado/mkk-atlas9-main')
DEFAULT_CATALOG = Path('/home/aguado/Desktop/HIRES_keck_shared/hires_synple_catalog_seed.csv')
DEFAULT_GOLDEN = Path('/home/aguado/Desktop/HIRES_keck_shared/catalogs/golden_marked.csv')
DEFAULT_SILVER = Path('/home/aguado/Desktop/HIRES_keck_shared/catalogs/silver_marked.csv')
DEFAULT_INVENTORY = Path('/home/aguado/Desktop/HIRES_keck_shared/catalogs/object_inventory_makee_science_ready.csv')
DEFAULT_PRODUCTS_ROOT = Path('/home/aguado/Desktop/HIRES_keck_shared/synple_products')
COMPARE_SCRIPT = Path('/home/aguado/Desktop/HIRES_keck_shared/hires_synple_compare.py')
ATLAS_CODES_DIR = Path('/home/aguado/atlas/codes')
ATLAS_PATH_TXT = ATLAS_CODES_DIR / 'path.txt'

A_SUN = {
    'C': 8.43,
    'O': 8.69,
    'Mg': 7.60,
    'Si': 7.51,
    'Ca': 6.34,
    'Ti': 4.95,
}


@dataclass
class ResolvedParams:
    object_label: str
    desi_id: str
    osiris_id: str
    teff: float
    logg: float
    feh: float
    ac: float
    cfe: float
    alpha_fe: float
    vmicro: float
    ferre_snr: float | None


def apply_overrides(params: ResolvedParams, feh: float | None = None, cfe: float | None = None, ac: float | None = None) -> ResolvedParams:
    new_feh = params.feh if feh is None else float(feh)
    new_cfe = params.cfe if cfe is None else float(cfe)
    if ac is None:
        new_ac = A_SUN['C'] + new_feh + new_cfe
    else:
        new_ac = float(ac)
        new_cfe = new_ac - A_SUN['C'] - new_feh
    return ResolvedParams(
        object_label=params.object_label,
        desi_id=params.desi_id,
        osiris_id=params.osiris_id,
        teff=params.teff,
        logg=params.logg,
        feh=new_feh,
        ac=new_ac,
        cfe=new_cfe,
        alpha_fe=params.alpha_fe,
        vmicro=params.vmicro,
        ferre_snr=params.ferre_snr,
    )


def object_products_dir(object_label: str, products_root: Path | None = None) -> Path:
    root = Path(products_root) if products_root is not None else DEFAULT_PRODUCTS_ROOT
    return root.expanduser() / str(object_label)


def build_default_compare_label(params: ResolvedParams) -> str:
    return f'[Fe/H]={params.feh:.1f}'


def load_compare_module():
    spec = importlib.util.spec_from_file_location('hires_synple_compare', COMPARE_SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def run_compare_stage(coadd_dir: Path, products_dir: Path, object_label: str, current_npz: Path, params: ResolvedParams, compare_models: list[str]):
    compare = load_compare_module()
    models = [compare.parse_model_arg(f'{build_default_compare_label(params)}|royalblue|{current_npz}')]
    for raw in compare_models:
        models.append(compare.parse_model_arg(raw))
    run_name = str(object_label)
    _atmos, _models, _logs, plots_dir = compare.ensure_products_layout(products_dir)
    compare.plot_feature_compare(coadd_dir, run_name, models, plots_dir / f'{run_name}_merged_features_synple_compare.png')
    compare.plot_iron_compare(coadd_dir, run_name, models, plots_dir / f'{run_name}_fe_quality_compare.png')


def constant_r_convolve(wave: np.ndarray, values: np.ndarray, resolving_power: float) -> np.ndarray:
    lnwave = np.log(wave)
    dln = float(np.median(np.diff(lnwave)))
    fwhm_pix = (1.0 / resolving_power) / dln
    sigma_pix = fwhm_pix / 2.3548200450309493
    return gaussian_filter1d(values, sigma_pix, mode='nearest')


def choose_vmicro(logg: float) -> float:
    if logg >= 4.2:
        return 1.0
    if logg >= 3.2:
        return 1.5
    return 2.0


def resolve_physical_params(object_label: str, row: SynpleCatalogRow, alpha_fe: float | None, vmicro: float | None) -> ResolvedParams:
    teff = row.ferre_teff if row.ferre_teff is not None else row.desi_teff
    logg = row.ferre_logg if row.ferre_logg is not None else row.desi_logg
    feh = row.ferre_feh if row.ferre_feh is not None else row.desi_feh
    cfe = row.ferre_cfe if row.ferre_cfe is not None else row.desi_cfe
    ac = row.ferre_ac if row.ferre_ac is not None else row.desi_ac
    if teff is None or logg is None or feh is None:
        raise ValueError(f'Stellar parameters incomplete for {object_label} / {row.desi_id}')
    if ac is None and cfe is not None:
        ac = A_SUN['C'] + feh + cfe
    if ac is None:
        ac = A_SUN['C'] + feh
        if cfe is None:
            cfe = 0.0
    if cfe is None:
        cfe = ac - A_SUN['C'] - feh
    return ResolvedParams(
        object_label=object_label,
        desi_id=row.desi_id,
        osiris_id=row.osiris_id,
        teff=teff,
        logg=logg,
        feh=feh,
        ac=ac,
        cfe=cfe,
        alpha_fe=alpha_fe if alpha_fe is not None else 0.4,
        vmicro=vmicro if vmicro is not None else choose_vmicro(logg),
        ferre_snr=row.ferre_snr,
    )


def make_model_stem(p: ResolvedParams) -> str:
    fe_token = str(p.feh).replace('-', 'm').replace('.', 'p')
    c_token = str(round(p.cfe, 2)).replace('-', 'm').replace('.', 'p')
    return f'atm_ferre_t{int(round(p.teff))}_g{p.logg:.1f}_fe{fe_token}_cfe{c_token}'


def run_mkk_model(params: ResolvedParams, out_dir: Path, kurucz_dir: Path) -> Path:
    out_dir.mkdir(parents=True, exist_ok=True)
    work_dir = out_dir / f'tmp_mkk_{make_model_stem(params)}'
    if work_dir.exists():
        shutil.rmtree(work_dir)
    work_dir.mkdir(parents=True)

    stem = make_model_stem(params)
    delta_c = params.ac - (A_SUN['C'] + params.feh)
    delta_alpha = params.alpha_fe
    cmd = [
        'perl',
        str(MKK_BIN),
        f'{params.teff:.1f}',
        f'{params.logg:.2f}',
        f'METALS={params.feh:.2f}',
        f'MICRO={params.vmicro:.1f}',
        f'NAME={stem}',
        f'C={delta_c:.2f}',
        f'O={delta_alpha:.2f}',
        f'Mg={delta_alpha:.2f}',
        f'Si={delta_alpha:.2f}',
        f'Ca={delta_alpha:.2f}',
        f'Ti={delta_alpha:.2f}',
    ]
    env = os.environ.copy()
    env['KURUCZ'] = str(kurucz_dir)
    proc = subprocess.run(cmd, cwd=work_dir, capture_output=True, text=True, env=env)
    if proc.returncode != 0:
        raise RuntimeError(f'mkk failed for {params.object_label}: {proc.stderr[-800:]}')

    produced = work_dir / f'{stem}.7'
    if not produced.exists():
        raise FileNotFoundError(f'Expected MKK output not found: {produced}')

    final_model = out_dir / produced.name
    shutil.copy2(produced, final_model)
    (out_dir / f'{stem}.mkk.stdout.txt').write_text(proc.stdout, encoding='utf-8')
    (out_dir / f'{stem}.mkk.stderr.txt').write_text(proc.stderr, encoding='utf-8')
    return final_model


def _format_atlas_signed_tenth(value: float) -> str:
    iv = int(round(abs(value) * 10.0))
    sign = 'p' if value >= 0 else 'm'
    return f'{sign}{iv:02d}'


def _latest_generated_gridsingle_script(codes_dir: Path, t0: float) -> Path:
    scripts = [fp for fp in codes_dir.glob('a*.sh') if fp.stat().st_mtime >= t0 - 1.0]
    if not scripts:
        raise FileNotFoundError('gridsingle did not generate any .sh script')
    scripts.sort(key=lambda fp: fp.stat().st_mtime, reverse=True)
    return scripts[0]


def run_atlas_gridsingle_fallback(params: ResolvedParams, out_dir: Path, iterations: int = 31) -> Path:
    out_dir.mkdir(parents=True, exist_ok=True)
    scratch_root = Path('/tmp/hires_synple_atlas_fallback') / params.object_label / make_model_stem(params)
    if scratch_root.exists():
        shutil.rmtree(scratch_root)
    scratch_root.mkdir(parents=True, exist_ok=True)

    original_path_txt = ATLAS_PATH_TXT.read_text(encoding='utf-8')
    lines = original_path_txt.splitlines()
    if len(lines) < 2:
        raise RuntimeError(f'Unexpected atlas path file format: {ATLAS_PATH_TXT}')
    new_lines = list(lines)
    new_lines[1] = str(scratch_root) + '/'
    ATLAS_PATH_TXT.write_text('\n'.join(new_lines) + '\n', encoding='utf-8')

    cmd = [
        './gridsingle',
        f'{params.teff:.3f}',
        f'{params.logg:.3f}',
        f'{params.feh:.3f}',
        f'{params.cfe:.3f}',
        f'{params.alpha_fe:.3f}',
        f'{params.vmicro:.1f}',
        str(int(iterations)),
    ]
    try:
        t0 = time.time()
        proc = subprocess.run(cmd, cwd=ATLAS_CODES_DIR, capture_output=True, text=True)
        if proc.returncode != 0:
            raise RuntimeError(f'gridsingle failed for {params.object_label}: {proc.stderr[-800:]}{proc.stdout[-800:]}')
        script_path = _latest_generated_gridsingle_script(ATLAS_CODES_DIR, t0)
        os.chmod(script_path, 0o755)
        proc2 = subprocess.run(['bash', str(script_path)], cwd=ATLAS_CODES_DIR, capture_output=True, text=True)
        if proc2.returncode != 0:
            raise RuntimeError(f'generated atlas script failed for {params.object_label}: {proc2.stderr[-800:]}{proc2.stdout[-1200:]}')
        mods = sorted(scratch_root.rglob('*.mod'), key=lambda fp: fp.stat().st_mtime, reverse=True)
        if not mods:
            raise FileNotFoundError(f'No fallback .mod produced under {scratch_root}')
        src = mods[0]
        final_model = out_dir / src.name
        shutil.copy2(src, final_model)
        (out_dir / f'{params.object_label}_gridsingle.stdout.txt').write_text(proc.stdout, encoding='utf-8')
        (out_dir / f'{params.object_label}_gridsingle.stderr.txt').write_text(proc.stderr, encoding='utf-8')
        (out_dir / f'{params.object_label}_atlas_script.stdout.txt').write_text(proc2.stdout, encoding='utf-8')
        (out_dir / f'{params.object_label}_atlas_script.stderr.txt').write_text(proc2.stderr, encoding='utf-8')
        return final_model
    finally:
        ATLAS_PATH_TXT.write_text(original_path_txt, encoding='utf-8')


def run_synple_model(model_path: Path, out_dir: Path, vmicro: float, resolving_power: float, wmin: float, wmax: float, nthreads: int, samples_per_fwhm: float) -> Path:
    out_dir.mkdir(parents=True, exist_ok=True)
    mean_wave = 0.5 * (wmin + wmax)
    dw_log = mean_wave / (resolving_power * samples_per_fwhm)

    wave, flux, cont = mpsyn(
        str(model_path),
        (wmin, wmax),
        dw=-dw_log,
        vmicro=vmicro,
        nthreads=nthreads,
    )
    flux_r = constant_r_convolve(wave, flux, resolving_power)
    cont_r = constant_r_convolve(wave, cont, resolving_power)
    norm_r = np.divide(flux_r, cont_r, out=np.full_like(flux_r, np.nan), where=cont_r != 0.0)

    txt_path = out_dir / 'synthetic_3800_8000_R37500.txt'
    npz_path = out_dir / 'synthetic_3800_8000_R37500.npz'
    meta_path = out_dir / 'synthetic_3800_8000_R37500.meta.json'

    arr = np.column_stack((wave, flux_r, cont_r, norm_r))
    np.savetxt(txt_path, arr, fmt='%.8f %.10e %.10e %.10e', header='wave_A flux_Hlambda continuum_Hlambda normalized_flux')
    np.savez_compressed(
        npz_path,
        wave=wave,
        flux_r=flux_r,
        cont_r=cont_r,
        norm_r=norm_r,
        resolving_power=resolving_power,
        vmicro=vmicro,
        wmin=wmin,
        wmax=wmax,
        nthreads=nthreads,
        dw_log=dw_log,
        model_path=str(model_path),
    )
    meta = {
        'model_path': str(model_path),
        'resolving_power': resolving_power,
        'vmicro': vmicro,
        'wmin': wmin,
        'wmax': wmax,
        'nthreads': nthreads,
        'dw_log_proxy_A': dw_log,
    }
    meta_path.write_text(json.dumps(meta, indent=2, sort_keys=True) + '\\n', encoding='utf-8')
    return npz_path


def build_object_dirs(base_dir: Path):
    atmos_dir = base_dir / 'atmospheres'
    synple_root = base_dir / 'synple_models'
    logs_dir = base_dir / 'synple_logs'
    plots_dir = base_dir / 'plots'
    for d in (atmos_dir, synple_root, logs_dir, plots_dir):
        d.mkdir(parents=True, exist_ok=True)
    return atmos_dir, synple_root, logs_dir, plots_dir


def parse_args():
    p = argparse.ArgumentParser(description='Secondary legacy HIRES synthesis: adopts catalog parameters. Primary stage: hires_iron_equilibrium_pipeline.py')
    p.add_argument('--object', required=True, help='Object label, e.g. 10350 or full DESI ID')
    p.add_argument('--products-root', default=str(DEFAULT_PRODUCTS_ROOT), help='Root directory for shared synple products')
    p.add_argument('--products-dir', default=None, help='Explicit synple product directory for this object; overrides --products-root')
    p.add_argument('--catalog', default=str(DEFAULT_CATALOG), help='Primary DESI/OSIRIS seed catalog')
    p.add_argument('--golden-catalog', default=str(DEFAULT_GOLDEN), help='Fallback golden catalog used only when the object is absent from the primary catalog')
    p.add_argument('--silver-catalog', default=str(DEFAULT_SILVER), help='Fallback silver catalog used only when the object is absent from the primary catalog')
    p.add_argument('--inventory', default=str(DEFAULT_INVENTORY), help='HIRES observing inventory used to resolve object coordinates for fallback catalog matching')
    p.add_argument('--coord-match-arcsec', type=float, default=1.0, help='Maximum coordinate separation for fallback catalog matching')
    p.add_argument('--alpha-fe', type=float, default=None)
    p.add_argument('--vmicro', type=float, default=None)
    p.add_argument('--override-feh', type=float, default=None, help='Override [Fe/H] while keeping the rest of the object parameters fixed')
    p.add_argument('--override-cfe', type=float, default=None, help='Override [C/Fe] while keeping the rest of the object parameters fixed')
    p.add_argument('--override-ac', type=float, default=None, help='Override A(C); if set, [C/Fe] is recomputed from A(C) and [Fe/H]')
    p.add_argument('--kurucz-dir', default=str(DEFAULT_KURUCZ))
    p.add_argument('--atlas-fallback', action='store_true', default=True, help='If mkk fails, try atlas/codes/gridsingle fallback')
    p.add_argument('--force-atlas-fallback', action='store_true', help='Skip mkk and force the atlas/codes/gridsingle backup route')
    p.add_argument('--wmin', type=float, default=3800.0)
    p.add_argument('--wmax', type=float, default=8000.0)
    p.add_argument('--resolving-power', type=float, default=37500.0)
    p.add_argument('--samples-per-fwhm', type=float, default=4.0)
    p.add_argument('--nthreads', type=int, default=8)
    p.add_argument('--dry-run', action='store_true')
    p.add_argument('--compare', action='store_true', help='Generate merged_features and 9-line Fe compare plots after synthesis')
    p.add_argument('--coadd-dir', default=None, help='Observed coadd directory used only for compare plots')
    p.add_argument('--compare-model', action='append', default=[], help='Extra precomputed model as LABEL|COLOR|NPZ_PATH for compare plots')
    return p.parse_args()


def main():
    args = parse_args()
    base_dir = Path(args.products_dir).expanduser() if args.products_dir else object_products_dir(args.object, Path(args.products_root).expanduser())
    atmos_dir, synple_root, logs_dir, plots_dir = build_object_dirs(base_dir)

    rows = load_catalog_rows(args.catalog)
    fallback_rows = load_fallback_catalog_rows([args.golden_catalog, args.silver_catalog])
    object_coords = resolve_object_coordinates(args.object, args.inventory)
    row = None
    params = None
    stem = None
    syn_dir = None
    catalog_match_found = False
    catalog_match_error = None
    try:
        row = resolve_row(args.object, rows, fallback_rows=fallback_rows, object_coords=object_coords, match_radius_arcsec=args.coord_match_arcsec)
        params = resolve_physical_params(args.object, row, args.alpha_fe, args.vmicro)
        params = apply_overrides(params, feh=args.override_feh, cfe=args.override_cfe, ac=args.override_ac)
        stem = make_model_stem(params)
        syn_dir = synple_root / f'{stem}_R{int(round(args.resolving_power))}'
        catalog_match_found = True
    except Exception as exc:
        catalog_match_error = str(exc)

    payload = {
        'catalog_match_found': catalog_match_found,
        'catalog_match_error': catalog_match_error,
        'catalog_row': asdict(row) if row is not None else None,
        'resolved_params': asdict(params) if params is not None else None,
        'object_coords': list(object_coords) if object_coords is not None else None,
        'products_dir': str(base_dir),
        'atmospheres_dir': str(atmos_dir),
        'synple_dir': str(syn_dir) if syn_dir is not None else None,
        'plots_dir': str(plots_dir),
    }
    (logs_dir / f'{args.object}_synple_pipeline_meta.json').write_text(
        json.dumps(payload, indent=2, sort_keys=True) + '\\n',
        encoding='utf-8',
    )

    if args.dry_run:
        print(json.dumps(payload, indent=2, sort_keys=True))
        return

    if not catalog_match_found or row is None or params is None or syn_dir is None:
        raise SystemExit(catalog_match_error or f'Catalog match unresolved for {args.object}')

    if args.force_atlas_fallback:
        (logs_dir / f'{args.object}_mkk_failure.txt').write_text('Forced atlas/gridsingle fallback for backup test\n', encoding='utf-8')
        model_path = run_atlas_gridsingle_fallback(params, atmos_dir)
    else:
        try:
            model_path = run_mkk_model(params, atmos_dir, Path(args.kurucz_dir).expanduser())
        except Exception as exc:
            if not args.atlas_fallback:
                raise
            (logs_dir / f'{args.object}_mkk_failure.txt').write_text(str(exc) + '\n', encoding='utf-8')
            model_path = run_atlas_gridsingle_fallback(params, atmos_dir)
    npz_path = run_synple_model(
        model_path=model_path,
        out_dir=syn_dir,
        vmicro=params.vmicro,
        resolving_power=args.resolving_power,
        wmin=args.wmin,
        wmax=args.wmax,
        nthreads=args.nthreads,
        samples_per_fwhm=args.samples_per_fwhm,
    )
    if args.compare:
        if args.coadd_dir is None:
            raise SystemExit('--coadd-dir is required when --compare is used')
        run_compare_stage(Path(args.coadd_dir).expanduser(), base_dir, args.object, npz_path, params, args.compare_model)
    print(model_path)
    print(npz_path)


if __name__ == '__main__':
    main()
