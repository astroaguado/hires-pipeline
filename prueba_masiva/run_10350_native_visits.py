#!/usr/bin/env python3
"""DESI 10350 only: native MAKEE inputs, RV before alignment, nightly products."""
from pathlib import Path
import csv
import hashlib
import importlib.util
import json
import shutil
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from astropy.io import fits

ROOT = Path(__file__).resolve().parent
SLUG = '10350__10350_red'
OUT = ROOT / 'outputs_all' / SLUG
STAGE = ROOT / 'staged_inputs_all' / SLUG
OLD = Path('/home/aguado/Desktop/desi/keck_2026A/HIRES_sci_10350_combined/extracted')
NEW = Path('/home/aguado/Desktop/desi/keck_2026A_bis2/HIRES_sci_10350_20260623/KOA_29451/HIRES/extracted')
PROTECTED = Path('/home/aguado/Desktop/desi/keck_2026A/output_hires_10350/rebin2x2_plus20260623_oldblue_rescue_test')

def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

def write_csv(path, rows):
    with path.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def finalize_reports():
    """Separate historical products and collect standard post-alignment RVs."""
    backup = Path((OUT / 'native_run_backup.txt').read_text().strip())
    historical = OUT / 'previous_12_exposures'
    historical.mkdir(exist_ok=True)
    for old in (backup / 'outputs').iterdir():
        current = OUT / old.name
        if current.is_file() and not (historical / old.name).exists():
            current.rename(historical / old.name)
    for suffix in ['csv', 'txt']:
        shutil.copy2(OUT / f'10350_red_native_rv_strategy.{suffix}', OUT / f'10350_red_rv_strategy.{suffix}')
    aligned, summaries = [], []
    for path in sorted((OUT / 'native_visits').glob('*/10350_red_rv_strategy.csv')):
        with path.open() as f:
            rows = list(csv.DictReader(f))
        for row in rows:
            aligned.append(dict(date_utc=path.parent.name, **row))
        blue = [r for r in rows if r['ccd'] == 'ccd1']
        measured = [float(r['chosen_rv']) for r in blue if r['chosen_source'] in {'primary', 'secondary'} and r['chosen_rv']]
        summaries.append(dict(date_utc=path.parent.name, n_rows=len(blue), n_direct_measurements=len(measured), mean_rv_kms=float(np.mean(measured)), dispersion_kms=float(np.std(measured, ddof=1))))
    write_csv(OUT / '10350_red_aligned_rv_strategy.csv', aligned)
    write_csv(OUT / '10350_blue_rv_by_visit_aligned.csv', summaries)
    readme = OUT / 'README_native_visits.txt'
    text = readme.read_text().replace('Previous root-level coadds and RV strategy files belong to the earlier 12-exposure run and are retained for comparison.', 'previous_12_exposures/: archived products of the earlier 12-exposure run. Root 10350_red_rv_strategy.csv now contains native, pre-alignment RVs.')
    text += ('\n10350_red_aligned_rv_strategy.csv and 10350_blue_rv_by_visit_aligned.csv: standard pipeline RVs AFTER pixel alignment, supplied separately for comparison.\n'
             'The primary nightly statistics use native, pre-alignment RVs and contain all 16 direct blue measurements.\n'
             'CCD3 Err is absent for HI.20260527.21174.64; its red RV is inherited from blue, not independently measured.\n'
             'CCF uses a discrete correlation maximum without subpixel refinement; lag spacing is approximately 1 km/s in May and 2 km/s in June. Reported dispersion is empirical, not a complete uncertainty budget.\n')
    readme.write_text(text)
    summary_path = ROOT / 'summary_all_objects.csv'
    if summary_path.exists():
        shutil.copy2(summary_path, backup / 'summary_all_objects_before_native_update.csv')
        with summary_path.open() as f:
            reader = csv.DictReader(f)
            fields = reader.fieldnames
            records = list(reader)
        records = [r for r in records if r['run_name'] != '10350_red']
        records.append(dict(group_id='10350', preferred_name='10350', run_name='10350_red', **{'class': 'science'}, setup_suffix='red', status='ok', message='16 exposures; 4 UTC visits; native sampling; RV before alignment; per-visit handle+postprocess; missing CCD3 Err for 20260527.21174.64', log_file=str(ROOT / 'logs_all' / f'{SLUG}_native.log'), output_dir=str(OUT), n_outputs=str(sum(1 for p in OUT.rglob('*') if p.is_file() and 'previous_12_exposures' not in p.parts))))
        with summary_path.with_suffix('.csv.tmp').open('w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=fields)
            w.writeheader()
            w.writerows(records)
        summary_path.with_suffix('.csv.tmp').replace(summary_path)

def main():
    base = load('native_base', ROOT.parent / 'hires_handle_base.py')
    post = load('native_post', ROOT.parent / 'hires_postprocess.py')
    inventory = Path('/home/aguado/Desktop/desi/keck_2025A/HIRES_sci_9103/object_inventory_makee_science_ready.csv')
    with inventory.open() as f:
        rows = list(csv.reader(f))
    row = next(r for r in rows if r[0] == '10350')
    exposures = set(row[7].split('; ')) | {'HI.20260623.21287.94', 'HI.20260623.23723.71', 'HI.20260623.25560.65'}
    assert len(exposures) == 16
    metadata = []
    for exp in sorted(exposures):
        source = NEW if '20260623' in exp else OLD
        for c in range(1, 4):
            srcdir = source / f'makee/ccd{c}/fits'
            dest = STAGE / f'makee/ccd{c}/fits'
            dest.mkdir(parents=True, exist_ok=True)
            for kind in ['Flux', 'Err', 'Flat']:
                src = srcdir / f'{exp}_{c}_{kind}.fits.gz'
                if not src.exists():
                    if c == 1:
                        raise FileNotFoundError(src)
                    print('MISSING NONBLUE INPUT', src, flush=True)
                    continue
                target = dest / src.name
                if target.is_symlink():
                    assert target.resolve() == src.resolve(), target
                elif not target.exists():
                    target.symlink_to(src.resolve())
                else:
                    assert target.read_bytes() == src.read_bytes(), target
            src = srcdir / f'{exp}_{c}_Flux.fits.gz'
            h = fits.getheader(src)
            npix = 2028 if source == NEW else 4056
            assert h['NAXIS1'] == npix
            metadata.append(dict(exposure=exp, ccd=f'ccd{c}', date_utc=h['DATE-OBS'], exptime=h['EXPTIME'], npix=npix, binning=h.get('BINNING'), heliocentric=h.get('HELIOCNT'), source=str(src), sha256=hashlib.sha256(src.read_bytes()).hexdigest()))
    write_csv(OUT / '10350_native_input_manifest.csv', metadata)
    config = base.build_config(base_path=str(STAGE), dates=[''], ccds=['ccd1', 'ccd2', 'ccd3'], target_label='10350_red', allowed_base_exposures=exposures, output_dir=str(OUT))
    base.apply_runtime_config(config)
    data = base.filter_tree_to_allowed_exposures(base.inspect_makee_tree(STAGE, [''], config['ccds']), exposures)
    spectra = base.load_all_spectra(data)
    assert set(spectra) == exposures
    assert all('ccd1' in s for s in spectra.values())
    ref = base.choose_reference_exposure_by_snr(spectra)
    ra, dec = base.infer_target_coordinates(spectra, ref)
    loa = base.lookup_loa_vrad(ra, dec, config['loa_catalog_path'], coord_tol_arcsec=config['loa_coord_tol_arcsec'], search_box_deg=config['loa_search_box_deg'])
    detail = base.measure_individual_rv_candidates(spectra, ref, config, loa_match=loa)
    detail = base.select_individual_rvs(detail, config)
    base.write_rv_strategy_report(detail, OUT, '10350_red_native')
    blue = []
    for exp in sorted(exposures):
        info = detail['exposures'][exp]['ccd1']
        value, source, decision = base.choose_ccd1_rv(info['primary_rv'], info['secondary_rv'], detail['loa_vrad'])
        meta = next(m for m in metadata if m['exposure'] == exp and m['ccd'] == 'ccd1')
        blue.append(dict(exposure=exp, date_utc=meta['date_utc'], exptime=meta['exptime'], npix=meta['npix'], rv_blue_kms=value, rv_primary_kms=info['primary_rv'], rv_secondary_kms=info['secondary_rv'], source=source, decision=decision, pipeline_chosen_rv=info['chosen_rv'], pipeline_source=info['chosen_source']))
    write_csv(OUT / '10350_blue_rv_native_exposures.csv', blue)
    summary = []
    fig, ax = plt.subplots(figsize=(8, 4.5))
    for i, date in enumerate(sorted({r['date_utc'] for r in blue})):
        values = np.array([r['rv_blue_kms'] for r in blue if r['date_utc'] == date], dtype=float)
        valid = values[np.isfinite(values)]
        mean, std = np.mean(valid), np.std(valid, ddof=1)
        summary.append(dict(date_utc=date, n_exposures=len(values), n_valid=len(valid), mean_rv_kms=mean, dispersion_kms=std, min_rv_kms=min(valid), max_rv_kms=max(valid)))
        ax.scatter(i + np.linspace(-.12, .12, len(values)), values, color='0.5', s=24)
        ax.errorbar(i, mean, yerr=std, fmt='o', capsize=5, color='navy')
    write_csv(OUT / '10350_blue_rv_by_visit.csv', summary)
    ax.set_xticks(range(len(summary)), [r['date_utc'] for r in summary])
    ax.set_ylabel('Heliocentric RV (km/s)')
    ax.set_title('DESI 10350: blue RV, native sampling; mean ± sample SD')
    ax.grid(alpha=.2)
    fig.tight_layout()
    fig.savefig(OUT / '10350_blue_rv_by_visit.png', dpi=180)
    fig.savefig(OUT / '10350_blue_rv_by_visit.pdf')
    plt.close(fig)
    (OUT / 'README_native_visits.txt').write_text(
        'Native MAKEE sampling: May 4056 pixels, June 2028 pixels. No artificial binning.\n'
        '10350_red_native_rv_strategy.csv: all 3 arms, before inter-exposure alignment.\n'
        '10350_blue_rv_native_exposures.csv: direct blue measurements (4200–4350 A); no donor substitution.\n'
        '10350_blue_rv_by_visit.csv: unweighted mean and sample standard deviation (ddof=1), not standard error.\n'
        'Dates are UTC DATE-OBS. MAKEE heliocentric correction is already applied.\n'
        'Native sampling does not remove the normal CCF interpolation to a log-wavelength grid.\n'
        'native_visits/: standard mass-test handle and postprocess per night; their RV reports are after alignment.\n'
        'Previous root-level coadds and RV strategy files belong to the earlier 12-exposure run and are retained for comparison.\n'
        'Preferred binned experiment is unchanged.\n')
    print('NATIVE RV SUMMARY', json.dumps(summary, indent=2), flush=True)
    for date in sorted({r['date_utc'] for r in blue}):
        visit_out = OUT / 'native_visits' / date
        visit_out.mkdir(parents=True, exist_ok=True)
        visit_config = dict(config, allowed_base_exposures={r['exposure'] for r in blue if r['date_utc'] == date}, output_dir=str(visit_out))
        print('RUNNING VISIT', date, flush=True)
        base.main(visit_config)
        post.main(input_dir=visit_out, output_dir=visit_out)
    backup = Path((OUT / 'native_run_backup.txt').read_text().strip())
    before = json.loads((backup / 'protected_sha256.json').read_text())
    after = {str(p.relative_to(PROTECTED)): hashlib.sha256(p.read_bytes()).hexdigest() for p in PROTECTED.rglob('*') if p.is_file()}
    assert before == after, 'Protected experiment changed'
    finalize_reports()
    (OUT / 'native_run_complete.json').write_text(json.dumps(dict(exposures=len(exposures), visits=len(summary), protected_files_verified=len(after)), indent=2))
    print('COMPLETE: all visits and protected checksums verified', flush=True)

if __name__ == '__main__':
    main()
