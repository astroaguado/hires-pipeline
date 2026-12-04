#!/usr/bin/env python3
"""
HIRES + MAKEE handling pipeline

Current scope:
- inspect MAKEE tree and read headers
- reconstruct wavelength solutions
- load Flux / Err / Flat products
- match orders by wavelength overlap
- measure integer-pixel shifts between exposures
- align exposures to a reference
- generate QA PDFs across exposures
- coadd aligned spectra order by order
- merge coadded orders per CCD
- save coadd and merged products

Notes
-----
Headers are still read and retained in the tree inspection step so they remain
available for future metadata-driven extensions.
"""

from __future__ import annotations

import csv
import json
import types
import hashlib
import gzip
import os
import importlib.util
import re
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits


DIAG_PATH = Path('/home/aguado/Desktop/HIRES_keck_shared/hires_diagnostic_plots.py')
diag_spec = importlib.util.spec_from_file_location('hires_diag', DIAG_PATH)
diag = importlib.util.module_from_spec(diag_spec)
diag_spec.loader.exec_module(diag)

ARM_QA_PATH = Path('/home/aguado/Desktop/HIRES_keck_shared/hires_arm_qa.py')
arm_qa = None
if ARM_QA_PATH.exists():
    armqa_spec = importlib.util.spec_from_file_location('hires_arm_qa', ARM_QA_PATH)
    arm_qa = importlib.util.module_from_spec(armqa_spec)
    armqa_spec.loader.exec_module(arm_qa)

RV_TEMPLATE_PRESETS = {
    'desi_1917': '/home/aguado/Desktop/desi/desi_1917/def',
    'sausage': '/home/aguado/Desktop/streams/uves/sausage_data',
}

RV_TEMPLATE_FILES = {
    'desi_1917': {
        'ccd1': 'desi_1917_blue.asc',
        'ccd2': 'desi_1917_green.asc',
        'ccd3': 'desi_1917_red.asc',
    },
    'sausage': {
        'ccd1': 'dGY29057_blue.asc',
        'ccd2': 'dGY29057_green.asc',
        'ccd3': 'dGY29057_red.asc',
    },
}

RV_REGIONS = {
    'ccd1': [(4200.0, 4350.0)],
    'ccd2': [(5140.0, 5215.0), (5800.0, 6000.0)],
    'ccd3': [(6600.0, 7000.0)],
}

DEFAULT_CONFIG = {
    'base_path': '',
    'dates': [''],
    'ccds': ['ccd1', 'ccd2', 'ccd3'],
    'target_label': '',
    'reference_exposure': '',
    'allowed_base_exposures': None,
    'expected_products': {
        'Arc', 'DN', 'Err', 'Flat', 'Flux', 'profiles', 's2n', 'Sky', 'Sum', 'Var'
    },
    'coord_tolerance_arcsec': 5.0,
    'bad_exposures': set(),
    'qa_min_good_pixels': 50,
    'qa_snr_percentile': 90.0,
    'edge_trim': 20,
    'coadd_min_valid_fraction': 0.2,
    'coadd_preserve_regions': [(6550.0, 6580.0)],
    'coadd_preserve_min_pixels': 30,
    'coadd_union_orders': True,
    'detector_trace_plots': True,
    'trace_plot_roots': [],
    'trace_plot_sources': {},
    'coadd_scale_to_reference': False,
    'coadd_sigma_clip': 2.0,
    'coadd_rejection_mode': 'legacy',  # legacy | error_aware (opt-in)
    'coadd_bad_order_fraction': 0.2,
    'rv_mode': 'pixel_ccf',  # pixel_ccf | no_pixel_ccf | rv_native_first
    'rv_selection_policy': 'per_ccd_ccf',
    'rv_blue_feature': 'g_band',  # g_band | ca_hk
    'rv_independent_ccds': False,  # no RV inheritance between CCDs/exposures
    'rv_regions': None,  # override per CCD, wavelengths in air
    'native_rv_regions': {'ccd1': [(3925.0, 3975.0)]},
    'native_rv_anchor_ccd': 'ccd1',
    'native_rv_fallback_ccds': ['ccd2', 'ccd3'],
    'native_rv_velocity_range': (-1000.0, 1000.0),
    'native_rv_grid_step': 2.0,
    'native_rv_require_secondary': True,
    'native_rv_secondary_diagnostic_only': False,
    'native_rv_regions_by_exposure': {},
    'rv_strategy_note': '',
    'rv_nightly_mean_overrides': {},
    'rv_adopt_loa_all_ccds': False,
    'rv_loa_override_reason': '',
    'native_rv_template_tolerance': 3.0,
    'native_rv_template_files': {},
    'output_dir': '~/Desktop/desi/keck_2025A/output_hires',
    'rv_template_preset': 'desi_1917',
    'rv_template_dir': '',
    'rv_secondary_template_preset': 'sausage',
    'rv_secondary_template_dir': '',
    'rv_loa_compat_threshold': 15.0,
    'rv_ccd_fallback_threshold': 15.0,
    'loa_catalog_path': '/home/aguado/Desktop/desi/desi_candidates/loa-v2.0.fits',
    'loa_coord_tol_arcsec': 10.0,
    'loa_search_box_deg': 0.02,
}

# Mutable globals that legacy helper functions still read.
CCDS = list(DEFAULT_CONFIG['ccds'])
EXPECTED_PRODUCTS = set(DEFAULT_CONFIG['expected_products'])
COORD_TOLERANCE_ARCSEC = float(DEFAULT_CONFIG['coord_tolerance_arcsec'])
BAD_EXPOSURES = set(DEFAULT_CONFIG['bad_exposures'])
QA_MIN_GOOD_PIXELS = int(DEFAULT_CONFIG['qa_min_good_pixels'])
QA_SNR_PERCENTILE = float(DEFAULT_CONFIG['qa_snr_percentile'])
EDGE_TRIM = int(DEFAULT_CONFIG['edge_trim'])
COADD_MIN_VALID_FRACTION = float(DEFAULT_CONFIG['coadd_min_valid_fraction'])


def build_config(**overrides):
    cfg = dict(DEFAULT_CONFIG)
    cfg.update(overrides)
    cfg['rv_mode'] = overrides.get('rv_mode', os.environ.get('HIRES_RV_MODE', cfg['rv_mode']))
    if cfg.get('rv_regions') is None:
        feature = cfg.get('rv_blue_feature', 'g_band')
        if feature not in {'g_band', 'ca_hk'}:
            raise ValueError('rv_blue_feature must be g_band or ca_hk')
        cfg['rv_regions'] = {'ccd1': [(3925.,3975.)] if feature == 'ca_hk' else [(4200.,4350.)], 'ccd2': [(5160.,5195.)], 'ccd3': [(6540.,6585.)]}
    if cfg['rv_mode'] not in {'pixel_ccf', 'no_pixel_ccf', 'rv_native_first'}:
        raise ValueError('rv_mode must be pixel_ccf, no_pixel_ccf or rv_native_first')

    env_output_dir = os.environ.get('HIRES_OUTPUT_DIR', '').strip()
    if env_output_dir:
        cfg['output_dir'] = env_output_dir

    env_template_preset = os.environ.get('HIRES_RV_TEMPLATE_PRESET', '').strip()
    if env_template_preset:
        cfg['rv_template_preset'] = env_template_preset

    env_template_dir = os.environ.get('HIRES_RV_TEMPLATE_DIR', '').strip()
    if env_template_dir:
        cfg['rv_template_dir'] = env_template_dir

    env_secondary_preset = os.environ.get('HIRES_RV_SECONDARY_TEMPLATE_PRESET', '').strip()
    if env_secondary_preset:
        cfg['rv_secondary_template_preset'] = env_secondary_preset

    env_secondary_dir = os.environ.get('HIRES_RV_SECONDARY_TEMPLATE_DIR', '').strip()
    if env_secondary_dir:
        cfg['rv_secondary_template_dir'] = env_secondary_dir

    if cfg.get('dates') is None:
        cfg['dates'] = ['']
    cfg['dates'] = list(cfg.get('dates', ['']))
    cfg['ccds'] = list(cfg.get('ccds', ['ccd1', 'ccd2', 'ccd3']))
    cfg['expected_products'] = set(cfg.get('expected_products', DEFAULT_CONFIG['expected_products']))
    allowed = cfg.get('allowed_base_exposures')
    if allowed:
        cfg['allowed_base_exposures'] = {str(x) for x in allowed}
    else:
        cfg['allowed_base_exposures'] = None
    cfg['bad_exposures'] = {str(x) for x in cfg.get('bad_exposures', set())}
    return cfg


def apply_runtime_config(config):
    global CCDS, EXPECTED_PRODUCTS, COORD_TOLERANCE_ARCSEC, BAD_EXPOSURES
    global QA_MIN_GOOD_PIXELS, QA_SNR_PERCENTILE, EDGE_TRIM
    CCDS = list(config['ccds'])
    EXPECTED_PRODUCTS = set(config['expected_products'])
    COORD_TOLERANCE_ARCSEC = float(config['coord_tolerance_arcsec'])
    BAD_EXPOSURES = set(config['bad_exposures'])
    QA_MIN_GOOD_PIXELS = int(config['qa_min_good_pixels'])
    QA_SNR_PERCENTILE = float(config['qa_snr_percentile'])
    EDGE_TRIM = int(config['edge_trim'])


def trim_order_edges_inplace(wave, flux, err, flat=None, edge_trim=EDGE_TRIM):
    edge_trim = int(edge_trim)
    if edge_trim <= 0:
        return

    wave[:edge_trim] = np.nan
    wave[-edge_trim:] = np.nan
    flux[:edge_trim] = np.nan
    flux[-edge_trim:] = np.nan
    err[:edge_trim] = np.nan
    err[-edge_trim:] = np.nan
    if flat is not None:
        flat[:edge_trim] = np.nan
        flat[-edge_trim:] = np.nan


def resolve_template_spec(config, preset_key='rv_template_preset', dir_key='rv_template_dir'):
    preset = str(config.get(preset_key, 'desi_1917')).strip()
    if preset not in RV_TEMPLATE_PRESETS:
        raise ValueError(f'Unknown RV template preset: {preset}')
    explicit = str(config.get(dir_key, '')).strip()
    template_dir = explicit or RV_TEMPLATE_PRESETS[preset]
    template_files = dict(RV_TEMPLATE_FILES[preset])
    for arm, source_arm in config.get('rv_template_arm_map', {}).items():
        template_files[arm] = RV_TEMPLATE_FILES[preset][source_arm]
    return preset, template_dir, template_files


def resolve_template_dir(config):
    return resolve_template_spec(config)[1]


def resolve_secondary_template_dir(config):
    return resolve_template_spec(
        config,
        preset_key='rv_secondary_template_preset',
        dir_key='rv_secondary_template_dir',
    )[1]


def exposure_snr_score(exp_data):
    score = 0.0
    n_ccd = 0
    for ccd_payload in exp_data.values():
        flux = np.asarray(ccd_payload.get('flux'))
        err = np.asarray(ccd_payload.get('err'))
        good = np.isfinite(flux) & np.isfinite(err) & (err > 0)
        if np.count_nonzero(good) < 50:
            continue
        snr = np.nanmedian(flux[good] / err[good])
        if np.isfinite(snr):
            score += float(snr)
            n_ccd += 1
    return (score, n_ccd)


def choose_reference_exposure_by_snr(spectra):
    ranked = sorted(
        spectra,
        key=lambda exp: (
            exposure_snr_score(spectra[exp])[0],
            exposure_snr_score(spectra[exp])[1],
            exp,
        ),
        reverse=True,
    )
    return ranked[0]


# =========================
# BASIC FITS HELPERS
# =========================
def parse_exposure_and_product(filename: str) -> Tuple[str, str]:
    name = filename.replace(".fits.gz", "").replace(".fits", "")
    parts = name.rsplit("_", 2)

    if len(parts) != 3:
        raise ValueError(f"Unexpected filename format: {filename}")

    exposure_id = f"{parts[0]}_{parts[1]}"
    product = parts[2]
    return exposure_id, product


def read_header_from_gz_fits(filepath: Path) -> fits.Header:
    if str(filepath).endswith('.gz'):
        with gzip.open(filepath, "rb") as gz:
            with fits.open(gz) as hdul:
                return hdul[0].header
    with fits.open(filepath) as hdul:
        return hdul[0].header


def read_data_and_header_from_gz_fits(filepath: Path):
    if str(filepath).endswith('.gz'):
        with gzip.open(filepath, "rb") as gz:
            with fits.open(gz) as hdul:
                return hdul[0].data, hdul[0].header
    with fits.open(filepath) as hdul:
        return hdul[0].data, hdul[0].header


def extract_coordinates(
    header: fits.Header,
) -> Tuple[Optional[float], Optional[float], Optional[str]]:
    obj = header.get("OBJECT", None)
    ra = header.get("RA", None)
    dec = header.get("DEC", None)

    if ra is not None and dec is not None:
        try:
            return float(ra), float(dec), obj
        except Exception:
            pass

        try:
            c = SkyCoord(ra, dec, unit=(u.hourangle, u.deg))
            return c.ra.deg, c.dec.deg, obj
        except Exception:
            pass

        try:
            c = SkyCoord(ra, dec, unit=(u.deg, u.deg))
            return c.ra.deg, c.dec.deg, obj
        except Exception:
            pass

    return None, None, obj


def angular_separation_arcsec(
    ra1_deg: float, dec1_deg: float, ra2_deg: float, dec2_deg: float
) -> float:
    c1 = SkyCoord(ra1_deg * u.deg, dec1_deg * u.deg)
    c2 = SkyCoord(ra2_deg * u.deg, dec2_deg * u.deg)
    return c1.separation(c2).arcsec



def infer_target_coordinates(spectra, ref_exp):
    coords = []
    for exp_data in spectra.values():
        for payload in exp_data.values():
            ra_deg = payload.get('ra_deg')
            dec_deg = payload.get('dec_deg')
            if ra_deg is None or dec_deg is None:
                continue
            coords.append((float(ra_deg), float(dec_deg)))
    if not coords:
        return (None, None)
    ra_mean = float(np.mean([c[0] for c in coords]))
    dec_mean = float(np.mean([c[1] for c in coords]))
    return (ra_mean, dec_mean)


def lookup_loa_vrad(ra_deg, dec_deg, catalog_path, coord_tol_arcsec=10.0, search_box_deg=0.02):
    if ra_deg is None or dec_deg is None:
        return None

    catalog_path = Path(catalog_path).expanduser()
    if not catalog_path.exists():
        return None

    target = SkyCoord(ra_deg * u.deg, dec_deg * u.deg)
    with fits.open(catalog_path, memmap=True) as hdul:
        data = hdul['SPECDIS'].data
        ra_arr = np.asarray(data['RA'], dtype=float)
        dec_arr = np.asarray(data['DEC'], dtype=float)
        dra = np.abs(ra_arr - ra_deg)
        ddec = np.abs(dec_arr - dec_deg)
        box = np.isfinite(ra_arr) & np.isfinite(dec_arr) & (dra < search_box_deg) & (ddec < search_box_deg)
        idx = np.where(box)[0]
        if idx.size == 0:
            return None

        cand = SkyCoord(ra_arr[idx] * u.deg, dec_arr[idx] * u.deg)
        sep = target.separation(cand).arcsec
        keep = np.where(sep <= coord_tol_arcsec)[0]
        if keep.size == 0:
            return None

        idx = idx[keep]
        sep = sep[keep]
        rows = data[idx]
        min_sep = float(np.min(sep))
        tied = np.where(np.abs(sep - min_sep) < 1e-6)[0]
        vrads = np.asarray(rows['VRAD'][tied], dtype=float)
        finite = np.isfinite(vrads)
        if not np.any(finite):
            return None
        vrad = float(np.median(vrads[finite]))
        tied_rows = rows[tied][finite]
        flags = np.asarray(tied_rows['FLAG'], dtype=int)
        order = np.argsort(flags)
        preferred = tied_rows[order[0]]
        return {
            'vrad': vrad,
            'sep_arcsec': min_sep,
            'nmatch': int(keep.size),
            'ntie': int(np.count_nonzero(finite)),
            'targetid': str(preferred['TARGETID']),
            'source_id': str(preferred['SOURCE_ID']),
            'flag': int(preferred['FLAG']),
            'ra_deg': float(preferred['RA']),
            'dec_deg': float(preferred['DEC']),
        }


def add_rv_metadata_to_header(header, rv_results=None, loa_match=None, rv_detail=None, rv_report_file=None):
    if rv_results is not None:
        if 'ccd1' in rv_results:
            header['RV_CCD1'] = (float(rv_results['ccd1']), 'km/s')
        if 'ccd2' in rv_results:
            header['RV_CCD2'] = (float(rv_results['ccd2']), 'km/s')
        if 'ccd3' in rv_results:
            header['RV_CCD3'] = (float(rv_results['ccd3']), 'km/s')
        header['RV_UNIT'] = 'km/s'

    if loa_match is not None:
        header['LOAVRAD'] = (float(loa_match['vrad']), 'LOA VRAD km/s')
        header['LOASEP'] = (float(loa_match['sep_arcsec']), 'LOA match sep arcsec')
        header['LOANMAT'] = (int(loa_match['nmatch']), 'LOA matches in radius')
        header['LOATIE'] = (int(loa_match['ntie']), 'LOA ties at min sep')
        header['LOAFLAG'] = (int(loa_match['flag']), 'LOA flag of preferred row')
        header['LOATGID'] = (str(loa_match['targetid']), 'LOA preferred TARGETID')
        header['LOASRCID'] = (str(loa_match['source_id']), 'LOA preferred SOURCE_ID')
        if rv_results is not None:
            if 'ccd1' in rv_results:
                header['DLOA1'] = (float(rv_results['ccd1']) - float(loa_match['vrad']), 'RVccd1-LOA km/s')
            if 'ccd2' in rv_results:
                header['DLOA2'] = (float(rv_results['ccd2']) - float(loa_match['vrad']), 'RVccd2-LOA km/s')
            if 'ccd3' in rv_results:
                header['DLOA3'] = (float(rv_results['ccd3']) - float(loa_match['vrad']), 'RVccd3-LOA km/s')

    if rv_detail is not None:
        header['RVSTRAT'] = ('INDIVID', 'Per-exposure RV strategy')
        header['RVTPL1'] = (rv_detail.get('primary_name', ''), 'Primary RV template')
        header['RVTPL2'] = (rv_detail.get('secondary_name', ''), 'Secondary RV template')
        if rv_detail.get('reference_exposure'):
            header['RVREFEXP'] = (rv_detail['reference_exposure'], 'Reference exposure for shifts')
        if rv_detail.get('global_ccd1_median') is not None:
            header['RVGLOB1'] = (float(rv_detail['global_ccd1_median']), 'Median chosen CCD1 RV')
        if rv_report_file is not None:
            header['RVRPT'] = (Path(rv_report_file).name, 'Per-exposure RV report')
        exposure_order = rv_detail.get('exposure_order', [])
        header['RVNEXP'] = (len(exposure_order), 'Number of exposures in RV report')
        for idx, exp in enumerate(exposure_order, start=1):
            tag = f'{idx:02d}'
            header[f'HIERARCH RV EXP {tag} NAME'] = exp
            for ccd in ('ccd1', 'ccd2', 'ccd3'):
                info = rv_detail.get('exposures', {}).get(exp, {}).get(ccd, {})
                primary_rv = info.get('primary_rv')
                if primary_rv is not None and np.isfinite(primary_rv):
                    header[f'HIERARCH RV EXP {tag} {ccd.upper()} PRI'] = float(primary_rv)
                secondary_rv = info.get('secondary_rv')
                if secondary_rv is not None and np.isfinite(secondary_rv):
                    header[f'HIERARCH RV EXP {tag} {ccd.upper()} SEC'] = float(secondary_rv)
                chosen_rv = info.get('chosen_rv')
                if chosen_rv is not None and np.isfinite(chosen_rv):
                    header[f'HIERARCH RV EXP {tag} {ccd.upper()} CHO'] = float(chosen_rv)
                anchor_rv = info.get('anchor_rv')
                if anchor_rv is not None and np.isfinite(anchor_rv):
                    header[f'HIERARCH RV EXP {tag} {ccd.upper()} ANC'] = float(anchor_rv)
                if info.get('decision'):
                    # HIERARCH strings cannot always use FITS CONTINUE cards.
                    # Keep full decisions in the RVRPT text report and RV JSON.
                    decision = str(info['decision'])
                    header[f'HIERARCH RV EXP {tag} {ccd.upper()} DEC'] = (
                        decision if len(decision) <= 40 else 'See RVRPT for full decision'
                    )


# =========================
# MAKEE TREE INSPECTION
# =========================
def inspect_makee_tree(
    base_path: Path,
    dates: List[str],
    ccds: List[str],
) -> Dict[str, Dict[str, dict]]:
    data: Dict[str, Dict[str, dict]] = defaultdict(lambda: defaultdict(dict))

    for date_rel in dates:
        for ccd in ccds:
            fits_dir = base_path / date_rel / "makee" / ccd / "fits"

            if not fits_dir.exists():
                print(f"[WARNING] Missing directory: {fits_dir}")
                continue

            files = sorted(fits_dir.glob("*.fits.gz")) + sorted(fits_dir.glob("*.fits"))
            files = [fp for fp in files if not fp.name.endswith('.fits') or not fp.with_suffix(fp.suffix + '.gz').exists()]
            if not files:
                print(f"[WARNING] No FITS files found in: {fits_dir}")
                continue

            for filepath in files:
                try:
                    exposure_id, product = parse_exposure_and_product(filepath.name)
                except ValueError as e:
                    print(f"[WARNING] {e}")
                    continue

                if exposure_id not in data[date_rel][ccd]:
                    data[date_rel][ccd][exposure_id] = {
                        "files": {},
                        "coords": (None, None),
                        "object": None,
                    }

                data[date_rel][ccd][exposure_id]["files"][product] = filepath

            for exposure_id in list(data[date_rel][ccd].keys()):
                info = data[date_rel][ccd][exposure_id]
                ref_file = info["files"].get("Flux", next(iter(info["files"].values())))

                try:
                    header = read_header_from_gz_fits(ref_file)
                    ra_deg, dec_deg, obj = extract_coordinates(header)
                    info["coords"] = (ra_deg, dec_deg)
                    info["object"] = obj
                except Exception as e:
                    print(f"[WARNING] Could not read header from {ref_file}: {e}")

    return data


def filter_tree_to_allowed_exposures(
    data: Dict[str, Dict[str, dict]],
    allowed_base_exposures: set[str],
) -> Dict[str, Dict[str, dict]]:
    filtered: Dict[str, Dict[str, dict]] = defaultdict(lambda: defaultdict(dict))

    for date_rel, ccd_map in data.items():
        for ccd, exp_map in ccd_map.items():
            for exposure_id, info in exp_map.items():
                base_exp = exposure_id.rsplit("_", 1)[0]
                if base_exp in allowed_base_exposures:
                    filtered[date_rel][ccd][exposure_id] = info

    return filtered


# =========================
# SPECTRAL RECONSTRUCTION
# =========================
def reconstruct_wavelength_makee(header, flux_data):
    """
    Reconstruct wavelength solution from MAKEE WV polynomial coefficients.
    """
    n_orders, n_pix = flux_data.shape
    wave = np.zeros((n_orders, n_pix))
    pixel = np.arange(n_pix, dtype=float)

    for order in range(n_orders):
        order_id = order + 1
        key0 = f"WV_0_{order_id:02d}"
        key4 = f"WV_4_{order_id:02d}"

        if key0 not in header or key4 not in header:
            raise RuntimeError(f"Missing wavelength keywords for order {order_id}")

        c0 = list(map(float, header[key0].split()))
        c4 = list(map(float, header[key4].split()))
        coeffs = c0 + c4

        lam = np.zeros_like(pixel, dtype=float)
        for k, c in enumerate(coeffs):
            lam += c * pixel**k

        wave[order] = lam

    return wave


def mask_placeholder_orders(flux, err, flat):
    """Exclude whole zero-filled extraction rows, never low/negative signal.

    Historical extracted products can have Flux=Flat=0 for an entire order
    with positive placeholder errors. Those rows are missing measurements.
    Preserve row numbering for the wavelength solution and trace provenance.
    """
    missing = np.all((flux == 0) & (flat == 0), axis=1)
    if not missing.any():
        return flux, err, flat, missing
    arrays = [np.array(a, dtype=float, copy=True) for a in (flux, err, flat)]
    for a in arrays:
        a[missing] = np.nan
    return *arrays, missing


def load_all_spectra(data):
    spectra = {}

    for date_rel in data:
        for ccd in data[date_rel]:
            for exposure_id, info in data[date_rel][ccd].items():
                if "Flux" not in info["files"] or "Err" not in info["files"]:
                    continue

                base_exp = exposure_id.rsplit("_", 1)[0]
                if base_exp in BAD_EXPOSURES:
                    continue

                flat_file = info["files"].get("Flat", None)
                if flat_file is None:
                    continue

                flux_data, flux_header = read_data_and_header_from_gz_fits(info["files"]["Flux"])
                err_data, _ = read_data_and_header_from_gz_fits(info["files"]["Err"])
                flat_data, _ = read_data_and_header_from_gz_fits(flat_file)

                flux_data, err_data, flat_data, missing_orders = mask_placeholder_orders(
                    flux_data, err_data, flat_data)
                if missing_orders.any():
                    print(f'[WARNING] {base_exp} {ccd}: masked zero-filled Flux/Flat orders '
                          f'{(np.flatnonzero(missing_orders) + 1).tolist()} (1-based)')

                wave = reconstruct_wavelength_makee(flux_header, flux_data)
                obj_name = flux_header.get("OBJECT", "UNKNOWN").strip().replace(" ", "_")

                if base_exp not in spectra:
                    spectra[base_exp] = {}

                ra_deg, dec_deg = info.get('coords', (None, None))
                spectra[base_exp][ccd] = {
                    "wave": wave,
                    "flux": flux_data,
                    "err": err_data,
                    "flat": flat_data,
                    "object": obj_name,
                    "ra_deg": ra_deg,
                    "dec_deg": dec_deg,
                    "experimental_orders": [int(x)-1 for x in str(flux_header.get("EDGEORD", "")).split(",") if x.strip()],
                }

    return spectra


def get_object_name(spectra, ref_exp):
    for ccd in spectra[ref_exp]:
        obj = spectra[ref_exp][ccd].get("object", None)
        if obj:
            obj = re.sub(r"\(.*?\)", "", obj)
            obj = obj.strip().replace(" ", "_").replace("/", "_")
            obj = re.sub(r"_+", "_", obj)
            return obj.strip("_") or "UNKNOWN"
    return "UNKNOWN"


# =========================
# ORDER COVERAGE / MATCHING
# =========================
def build_order_coverage_table(spectra):
    coverage = {}

    for exp in spectra:
        coverage[exp] = {}
        for ccd in spectra[exp]:
            wave = spectra[exp][ccd]["wave"]
            coverage[exp][ccd] = []

            for i in range(wave.shape[0]):
                wmin = np.nanmin(wave[i])
                wmax = np.nanmax(wave[i])
                coverage[exp][ccd].append(
                    {
                        "order_index": i,
                        "wmin": wmin,
                        "wmax": wmax,
                        "wcen": 0.5 * (wmin + wmax),
                    }
                )

    return coverage


def match_orders_by_overlap(coverage, ref_exp, other_exp, ccd, min_overlap_fraction=0.5):
    matches = []

    ref_orders = coverage[ref_exp][ccd]
    other_orders = coverage[other_exp][ccd]

    for ref_row in ref_orders:
        ref_i = ref_row["order_index"]
        ref_min = ref_row["wmin"]
        ref_max = ref_row["wmax"]
        ref_width = ref_max - ref_min

        best_match = None
        best_overlap = -1.0

        for oth_row in other_orders:
            oth_i = oth_row["order_index"]
            oth_min = oth_row["wmin"]
            oth_max = oth_row["wmax"]

            overlap = min(ref_max, oth_max) - max(ref_min, oth_min)
            if overlap > best_overlap:
                best_overlap = overlap
                best_match = oth_i

        overlap_fraction = best_overlap / ref_width if ref_width > 0 else 0.0

        if best_overlap > 0 and overlap_fraction >= min_overlap_fraction:
            matches.append(
                {
                    "ref_order": ref_i,
                    "other_order": best_match,
                    "overlap_angstrom": best_overlap,
                    "overlap_fraction": overlap_fraction,
                }
            )

    return matches


# =========================
# SHIFT MEASUREMENT / ALIGNMENT
# =========================
def measure_shift_one_order(
    ref_wave,
    ref_flux,
    oth_wave,
    oth_flux,
    max_shift_pixels=20,
    edge_trim=10,
    smooth_window=51,
):
    from scipy.interpolate import interp1d
    from scipy.ndimage import median_filter
    from scipy.signal import correlate

    wmin = max(np.nanmin(ref_wave), np.nanmin(oth_wave))
    wmax = min(np.nanmax(ref_wave), np.nanmax(oth_wave))
    if wmax <= wmin:
        return np.nan

    ref_mask = (ref_wave >= wmin) & (ref_wave <= wmax) & np.isfinite(ref_flux)
    oth_mask = (oth_wave >= wmin) & (oth_wave <= wmax) & np.isfinite(oth_flux)

    if ref_mask.sum() < 200 or oth_mask.sum() < 200:
        return np.nan

    ref_w = ref_wave[ref_mask]
    ref_f = ref_flux[ref_mask]
    oth_w = oth_wave[oth_mask]
    oth_f = oth_flux[oth_mask]

    interp_fun = interp1d(
        oth_w,
        oth_f,
        kind="linear",
        bounds_error=False,
        fill_value=np.nan,
    )
    oth_f_interp = interp_fun(ref_w)

    good = np.isfinite(ref_f) & np.isfinite(oth_f_interp)
    if good.sum() < 200:
        return np.nan

    ref_f = ref_f[good]
    oth_f_interp = oth_f_interp[good]

    ref_cont = median_filter(ref_f, size=smooth_window, mode="nearest")
    oth_cont = median_filter(oth_f_interp, size=smooth_window, mode="nearest")

    ref_hf = ref_f - ref_cont
    oth_hf = oth_f_interp - oth_cont

    if len(ref_hf) <= 2 * edge_trim + 50:
        return np.nan

    ref_hf = ref_hf[edge_trim:-edge_trim]
    oth_hf = oth_hf[edge_trim:-edge_trim]

    ref_hf = ref_hf - np.nanmedian(ref_hf)
    oth_hf = oth_hf - np.nanmedian(oth_hf)

    ref_std = np.nanstd(ref_hf)
    oth_std = np.nanstd(oth_hf)
    if ref_std == 0 or oth_std == 0:
        return np.nan

    ref_hf = ref_hf / ref_std
    oth_hf = oth_hf / oth_std

    corr = correlate(oth_hf, ref_hf, mode="full")
    lags = np.arange(-len(ref_hf) + 1, len(ref_hf))

    keep = np.abs(lags) <= max_shift_pixels
    corr = corr[keep]
    lags = lags[keep]

    if len(corr) == 0:
        return np.nan

    return float(lags[np.argmax(corr)])


def measure_exposure_shift_from_matches(
    spectra,
    coverage,
    ref_exp,
    other_exp,
    ccd,
    min_overlap_fraction=0.5,
    max_shift_pixels=20,
):
    matches = match_orders_by_overlap(
        coverage,
        ref_exp,
        other_exp,
        ccd,
        min_overlap_fraction=min_overlap_fraction,
    )

    order_shifts = []
    for m in matches:
        i_ref = m["ref_order"]
        i_oth = m["other_order"]

        ref_wave = spectra[ref_exp][ccd]["wave"][i_ref]
        ref_flux = spectra[ref_exp][ccd]["flux"][i_ref]
        oth_wave = spectra[other_exp][ccd]["wave"][i_oth]
        oth_flux = spectra[other_exp][ccd]["flux"][i_oth]

        shift = measure_shift_one_order(
            ref_wave, ref_flux, oth_wave, oth_flux, max_shift_pixels=max_shift_pixels
        )

        if np.isfinite(shift):
            order_shifts.append(shift)

    if len(order_shifts) == 0:
        return np.nan, []

    return float(np.median(order_shifts)), order_shifts


def robust_median_shift(order_shifts, mad_clip=2.0, min_keep=3, max_abs_shift=5.0):
    shifts = np.array(order_shifts, dtype=float)
    shifts = shifts[np.isfinite(shifts)]

    if len(shifts) == 0:
        return np.nan, [], []

    med = np.median(shifts)
    mad = np.median(np.abs(shifts - med))

    if mad == 0:
        keep_mask = np.abs(shifts - med) <= max_abs_shift
    else:
        sigma_robust = 1.4826 * mad
        keep_mask = (
            (np.abs(shifts - med) <= mad_clip * sigma_robust)
            & (np.abs(shifts) <= max_abs_shift)
        )

    kept = shifts[keep_mask]
    rejected = shifts[~keep_mask]

    if len(kept) < min_keep:
        kept = shifts[np.abs(shifts) <= max_abs_shift]
        rejected = shifts[np.abs(shifts) > max_abs_shift]

    if len(kept) == 0:
        return np.nan, [], shifts.tolist()

    final_shift = np.median(kept)
    return float(final_shift), kept.tolist(), rejected.tolist()


def measure_all_exposure_shifts(
    spectra,
    coverage,
    ref_exp,
    ccds=("ccd1", "ccd2", "ccd3"),
    min_overlap_fraction=0.5,
    max_shift_pixels=20,
    mad_clip=3.0,
    min_keep=4,
    max_abs_shift=5.0,
):
    shifts = {}

    for other_exp in spectra:
        if other_exp == ref_exp:
            continue

        shifts[other_exp] = {}

        for ccd in ccds:
            if ccd not in spectra[ref_exp] or ccd not in spectra[other_exp]:
                continue

            _, order_shifts = measure_exposure_shift_from_matches(
                spectra,
                coverage,
                ref_exp,
                other_exp,
                ccd,
                min_overlap_fraction=min_overlap_fraction,
                max_shift_pixels=max_shift_pixels,
            )

            final_shift, kept_shifts, rejected_shifts = robust_median_shift(
                order_shifts,
                mad_clip=mad_clip,
                min_keep=min_keep,
                max_abs_shift=max_abs_shift,
            )

            shifts[other_exp][ccd] = {
                "final_shift": final_shift,
                "raw_shifts": order_shifts,
                "kept_shifts": kept_shifts,
                "rejected_shifts": rejected_shifts,
            }

    return shifts


def apply_exposure_shifts(spectra, shifts, ref_exp):
    aligned = {}

    for exp in spectra:
        aligned[exp] = {}

        for ccd in spectra[exp]:
            wave = spectra[exp][ccd]["wave"].copy()
            flux = spectra[exp][ccd]["flux"].copy()
            err = spectra[exp][ccd]["err"].copy()
            flat = spectra[exp][ccd]["flat"].copy()

            if exp == ref_exp:
                applied_shift = 0
            else:
                if exp not in shifts or ccd not in shifts[exp]:
                    continue

                final_shift = shifts[exp][ccd]["final_shift"]
                if not np.isfinite(final_shift):
                    continue

                applied_shift = int(np.rint(-final_shift))
                flux = np.roll(flux, applied_shift, axis=1)
                err = np.roll(err, applied_shift, axis=1)
                flat = np.roll(flat, applied_shift, axis=1)

                if applied_shift > 0:
                    flux[:, :applied_shift] = np.nan
                    err[:, :applied_shift] = np.nan
                    flat[:, :applied_shift] = np.nan
                elif applied_shift < 0:
                    flux[:, applied_shift:] = np.nan
                    err[:, applied_shift:] = np.nan
                    flat[:, applied_shift:] = np.nan

            # Global edge trimming can be disabled per object with edge_trim=0.
            for iord in range(flux.shape[0]):
                trim_order_edges_inplace(
                    wave[iord],
                    flux[iord],
                    err[iord],
                    flat=flat[iord],
                    edge_trim=EDGE_TRIM,
                )

            aligned[exp][ccd] = {
                "wave": wave,
                "flux": flux,
                "err": err,
                "flat": flat,
                "applied_shift": applied_shift,
                "experimental_orders": spectra[exp][ccd].get("experimental_orders", []),
            }

    return aligned

# =========================
# QA
# =========================
def _estimate_order_snr(flux, err, percentile=90.0):
    good = np.isfinite(flux) & np.isfinite(err) & (err > 0)
    if np.sum(good) < 10:
        return np.nan
    sn = flux[good] / err[good]
    return np.nanpercentile(sn, percentile)


def qa_orders_across_exposures(
    aligned,
    coverage,
    ref_exp,
    output_pdf,
    ccd="ccd1",
    max_orders=None,
    min_good_pixels=QA_MIN_GOOD_PIXELS,
    snr_percentile=QA_SNR_PERCENTILE,
):
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages

    ref_wave = aligned[ref_exp][ccd]["wave"]
    ref_flux = aligned[ref_exp][ccd]["flux"]

    exposures = [exp for exp in aligned if ccd in aligned[exp]]

    matches_by_exp = {}
    for exp in exposures:
        matches = match_orders_by_overlap(coverage, ref_exp, exp, ccd)
        matches_by_exp[exp] = {m["ref_order"]: m["other_order"] for m in matches}

    n_orders = ref_flux.shape[0]
    if max_orders:
        n_orders = min(n_orders, max_orders)

    with PdfPages(output_pdf) as pdf:
        for iord in range(n_orders):
            fig, axes = plt.subplots(4, 1, figsize=(11, 10), sharex=True)
            ax_ref, ax_flux, ax_ratio, ax_comb = axes

            w = ref_wave[iord]
            f_ref = ref_flux[iord]
            f_ref = f_ref.copy()
            if EDGE_TRIM:
                f_ref[:EDGE_TRIM] = np.nan
                f_ref[-EDGE_TRIM:] = np.nan

            good = np.isfinite(w) & np.isfinite(f_ref)
            if np.sum(good) > min_good_pixels:
                ax_ref.plot(w[good], f_ref[good], color="k", lw=1.2)

            ax_ref.set_title(f"{ccd} — Order {iord} — Reference: {ref_exp}")
            ax_ref.set_ylabel("Flux")

            color_cycle = plt.rcParams["axes.prop_cycle"].by_key()["color"]
            icolor = 0
            flux_stack = []
            ivar_stack = []
            all_ratios = []
            snr_labels = []

            for exp in exposures:
                match_dict = matches_by_exp[exp]
                if iord not in match_dict:
                    continue

                ioth = match_dict[iord]
                # Diagnostic interpolation only; native science arrays stay intact.
                spec = aligned[exp][ccd]
                if exp == ref_exp:
                    f = spec["flux"][ioth]
                    e = spec["err"][ioth]
                else:
                    f, e, _ = _interp_order_to_grid(
                        spec["wave"][ioth], spec["flux"][ioth],
                        spec["err"][ioth], spec["flat"][ioth], w,
                    )
                f = f.copy()
                e = e.copy()
                
                if EDGE_TRIM:
                    f[:EDGE_TRIM] = np.nan
                    f[-EDGE_TRIM:] = np.nan
                    e[:EDGE_TRIM] = np.nan
                    e[-EDGE_TRIM:] = np.nan

                good_flux = np.isfinite(w) & np.isfinite(f)
                if np.sum(good_flux) < min_good_pixels:
                    continue

                if exp != ref_exp:
                    color = color_cycle[icolor % len(color_cycle)]
                    icolor += 1
                    ax_flux.plot(w[good_flux], f[good_flux], color=color, lw=0.6)
                else:
                    color = "k"

                valid = np.isfinite(f) & np.isfinite(e) & (e > 0)
                ivar = np.zeros_like(e)
                ivar[valid] = 1.0 / e[valid] ** 2
                flux_stack.append(f)
                ivar_stack.append(ivar)

                snr = _estimate_order_snr(f, e, percentile=snr_percentile)
                snr_labels.append((color, f"{exp}: {snr:.1f}"))

                good_ratio = np.isfinite(f) & np.isfinite(f_ref) & (f_ref != 0)
                if np.sum(good_ratio) > min_good_pixels:
                    ratio = f / f_ref
                    med = np.nanmedian(ratio[good_ratio])
                    mad = 1.4826 * np.nanmedian(np.abs(ratio[good_ratio] - med))

                    if np.isfinite(mad) and mad > 0:
                        keep = np.abs(ratio - med) < 5 * mad
                    else:
                        keep = good_ratio

                    ax_ratio.plot(w[keep], ratio[keep], color=color, lw=0.7)
                    all_ratios.append(ratio[keep])

            ax_flux.set_ylabel("Flux")

            if len(all_ratios) > 0:
                all_ratios = np.concatenate(all_ratios)
                med = np.nanmedian(all_ratios)
                mad = 1.4826 * np.nanmedian(np.abs(all_ratios - med))
                if np.isfinite(mad) and mad > 0:
                    ax_ratio.set_ylim(med - 5 * mad, med + 5 * mad)

            ax_ratio.axhline(1.0, ls="--", lw=0.7, color="0.4")
            ax_ratio.set_ylabel("Ratio")
            ax_ratio.set_title("Ratio")

            if len(flux_stack) > 0:
                flux_stack = np.array(flux_stack)
                ivar_stack = np.array(ivar_stack)

                wsum = np.nansum(ivar_stack, axis=0)
                good = wsum > 0

                combined = np.full_like(w, np.nan)
                combined_err = np.full_like(w, np.nan)

                combined[good] = np.nansum(flux_stack * ivar_stack, axis=0)[good] / wsum[good]
                combined_err[good] = np.sqrt(1.0 / wsum[good])

                ax_comb.plot(w[good], combined[good], color="navy", lw=1.2)

                snr_comb = _estimate_order_snr(combined, combined_err, percentile=snr_percentile)
                ax_comb.set_title(f"Combined order (S/N ≈ {snr_comb:.1f})")

            for i, (color, text) in enumerate(snr_labels):
                ax_comb.text(
                    0.01,
                    0.98 - i * 0.05,
                    text,
                    transform=ax_comb.transAxes,
                    color=color,
                    fontsize=8,
                    va="top",
                )

            ax_comb.set_ylabel("Flux")
            ax_comb.set_xlabel("Wavelength")

            for ax in axes:
                ax.grid(alpha=0.15)

            plt.tight_layout()
            pdf.savefig()
            plt.close()


# =========================
# COADD / MERGE / SAVE
# =========================


# =========================
# COADD / MERGE / SAVE
# =========================
def _interp_order_to_grid(src_wave, src_flux, src_err, src_flat, dest_wave):
    from scipy.interpolate import interp1d

    src_wave = np.asarray(src_wave, dtype=float)
    dest_wave = np.asarray(dest_wave, dtype=float)

    def _interp(values):
        values = np.asarray(values, dtype=float)
        good = np.isfinite(src_wave) & np.isfinite(values)
        if np.count_nonzero(good) < 4:
            return np.full(dest_wave.shape, np.nan)
        w = src_wave[good]
        v = values[good]
        order = np.argsort(w)
        w = w[order]
        v = v[order]
        keep = np.concatenate(([True], np.diff(w) > 0))
        w = w[keep]
        v = v[keep]
        if len(w) < 4:
            return np.full(dest_wave.shape, np.nan)
        interp = interp1d(w, v, kind='linear', bounds_error=False, fill_value=np.nan)
        return np.array(interp(dest_wave), dtype=float)

    return _interp(src_flux), _interp(src_err), _interp(src_flat)


def coadd_aligned_spectra(
    aligned,
    coverage,
    ref_exp,
    ccds=('ccd1', 'ccd2', 'ccd3'),
    edge_trim=EDGE_TRIM,
    min_overlap_fraction=0.5,
    sigma_clip=2.0,
    min_n_for_clip=3,
    min_valid_fraction=COADD_MIN_VALID_FRACTION,
    preserve_regions=(),
    preserve_min_pixels=30,
    rejection_mode='legacy',
    bad_order_fraction=0.2,
    rejection_report=None,
):
    if rejection_mode not in ('legacy', 'error_aware'):
        raise ValueError('Unknown coadd rejection mode')
    if rejection_mode == 'error_aware' and (sigma_clip is None or sigma_clip <= 0):
        raise ValueError('error_aware requires a positive coadd_sigma_clip (recommended 5)')
    coadd = {}

    for ccd in ccds:
        if ccd not in aligned.get(ref_exp, {}):
            continue

        ref_wave = aligned[ref_exp][ccd]['wave']
        n_ref_orders, n_pix = ref_wave.shape

        coadd_flux = np.full((n_ref_orders, n_pix), np.nan)
        coadd_err = np.full((n_ref_orders, n_pix), np.nan)
        coadd_flat = np.full((n_ref_orders, n_pix), np.nan)
        coadd_nexp = np.zeros((n_ref_orders, n_pix), dtype=int)
        coadd_nreject = np.zeros((n_ref_orders, n_pix), dtype=int)
        experimental = np.zeros((n_ref_orders, n_pix), dtype=np.uint8)

        available_exps = [exp for exp in aligned if ccd in aligned[exp]]

        for iref in range(n_ref_orders):
            flux_stack = []
            ivar_stack = []
            flat_stack = []
            used_exps = []
            ref_wave_order = ref_wave[iref]

            for exp in available_exps:
                if exp == ref_exp:
                    flux = aligned[exp][ccd]['flux'][iref].copy()
                    err = aligned[exp][ccd]['err'][iref].copy()
                    flat = aligned[exp][ccd]['flat'][iref].copy()
                else:
                    matches = match_orders_by_overlap(
                        coverage,
                        ref_exp,
                        exp,
                        ccd,
                        min_overlap_fraction=min_overlap_fraction,
                    )
                    match_dict = {m['ref_order']: m['other_order'] for m in matches}
                    if iref not in match_dict:
                        continue
                    ioth = match_dict[iref]
                    flux, err, flat = _interp_order_to_grid(
                        aligned[exp][ccd]['wave'][ioth],
                        aligned[exp][ccd]['flux'][ioth],
                        aligned[exp][ccd]['err'][ioth],
                        aligned[exp][ccd]['flat'][ioth],
                        ref_wave_order,
                    )

                if edge_trim:
                    flux[:edge_trim] = np.nan
                    flux[-edge_trim:] = np.nan
                    err[:edge_trim] = np.nan
                    err[-edge_trim:] = np.nan
                    flat[:edge_trim] = np.nan
                    flat[-edge_trim:] = np.nan

                good = np.isfinite(flux) & np.isfinite(err) & (err > 0)
                source_order = iref if exp == ref_exp else ioth
                if source_order in aligned[exp][ccd].get('experimental_orders', []):
                    experimental[iref, good] = 1
                ivar = np.zeros_like(err)
                ivar[good] = 1.0 / (err[good] ** 2)

                used_exps.append(exp)
                flux_stack.append(flux)
                ivar_stack.append(ivar)
                flat_stack.append(flat)

            if len(flux_stack) == 0:
                continue

            flux_stack = np.array(flux_stack)
            ivar_stack = np.array(ivar_stack)
            flat_stack = np.array(flat_stack)

            n_exp_pix = np.sum(ivar_stack > 0, axis=0)
            use_clip = (sigma_clip is not None) & (n_exp_pix >= min_n_for_clip)

            median_flux = np.nanmedian(flux_stack, axis=0)
            mad = np.nanmedian(np.abs(flux_stack - median_flux), axis=0)
            sigma_robust = 1.4826 * mad
            sigma_robust[sigma_robust == 0] = np.nan

            diff = np.abs(flux_stack - median_flux)
            clip_mask = np.ones_like(flux_stack, dtype=bool)

            if rejection_mode == 'error_aware':
                from hires_exposure_coadd import combine as reject_exposures
                quoted_err = np.sqrt(np.divide(1., ivar_stack, out=np.full(ivar_stack.shape, np.nan), where=ivar_stack > 0))
                rejection = reject_exposures(flux_stack[:, None, :], quoted_err[:, None, :],
                                             sigma_clip=sigma_clip, order_bad_fraction=bad_order_fraction)
                clip_mask = rejection['keep'][:, 0, :]
                if rejection_report is not None:
                    for iexp, exp in enumerate(used_exps):
                        reasons = rejection['reason'][iexp, 0]
                        if np.any(reasons):
                            rejection_report.append(dict(ccd=ccd, reference=ref_exp, reference_order=iref+1,
                                exposure=exp, pixel_rejected=int(np.sum(reasons == 1)),
                                order_rejected=int(np.sum(reasons == 2)), sigma_clip=float(sigma_clip)))
            elif sigma_clip is not None:
                clip_mask = (diff <= (sigma_clip * sigma_robust)) | ~np.isfinite(sigma_robust)[None, :]
                for iexp in range(flux_stack.shape[0]):
                    clip_mask[iexp, ~use_clip] = True
            coadd_nreject[iref] = np.sum((ivar_stack > 0) & ~clip_mask, axis=0)

            flux_stack = np.where(clip_mask, flux_stack, np.nan)
            ivar_stack = np.where(clip_mask, ivar_stack, 0.0)

            weight_sum = np.nansum(ivar_stack, axis=0)
            weighted_flux_sum = np.nansum(flux_stack * ivar_stack, axis=0)
            good_pix = weight_sum > 0

            coadd_flux[iref, good_pix] = weighted_flux_sum[good_pix] / weight_sum[good_pix]
            coadd_err[iref, good_pix] = np.sqrt(1.0 / weight_sum[good_pix])
            coadd_nexp[iref, :] = np.sum(ivar_stack > 0, axis=0)
            coadd_flat[iref] = np.nanmedian(flat_stack, axis=0)

        valid_fraction = np.sum(np.isfinite(coadd_flux), axis=1) / float(n_pix)
        keep_orders = valid_fraction >= float(min_valid_fraction)
        for lo, hi in preserve_regions:
            line_pixels = np.isfinite(coadd_flux) & (ref_wave >= lo) & (ref_wave <= hi)
            keep_orders |= np.sum(line_pixels, axis=1) >= int(preserve_min_pixels)
        if not np.any(keep_orders):
            keep_orders = valid_fraction > 0
        dropped = np.where(~keep_orders)[0]
        if dropped.size:
            print(f"Dropping truncated {ccd} orders: {dropped.tolist()} (valid fraction < {float(min_valid_fraction):.2f})")

        coadd[ccd] = {
            'wave': ref_wave[keep_orders].copy(),
            'flux': coadd_flux[keep_orders],
            'err': coadd_err[keep_orders],
            'flat': coadd_flat[keep_orders],
            'nexp': coadd_nexp[keep_orders],
            'nreject': coadd_nreject[keep_orders],
            'experimental': experimental[keep_orders],
        }

    return coadd


def choose_arm_references(spectra, preferred, prefer_coverage=True):
    result = {}
    for ccd in sorted({c for p in spectra.values() for c in p}):
        available = [e for e in spectra if ccd in spectra[e]]
        if not prefer_coverage and preferred in available:
            result[ccd] = preferred
            continue
        def score(e):
            p = spectra[e][ccd]
            valid = np.isfinite(p['flux']) & np.isfinite(p['err']) & (p['err'] > 0)
            norders = int(np.sum(valid.sum(axis=1) >= 30))
            return (norders, int(valid.sum()), e == preferred)
        result[ccd] = max(available, key=score)
    return result


def coadd_with_full_coverage(aligned, coverage, ref_exp, ccds=('ccd1','ccd2','ccd3'), **kwargs):
    """Use a real reference per arm and append orders missing from its footprint.

    Rows may originate from different native grids. Padding is NaN/zero; no
    fabricated data or additional exposure is inserted in the combination.
    """
    result = {}
    references = choose_arm_references(aligned, ref_exp)
    for ccd in ccds:
        if ccd not in references:
            continue
        ref = references[ccd]
        print(f'Coverage reference {ccd}: {ref}')
        combined = coadd_aligned_spectra(aligned, coverage, ref, ccds=(ccd,), **kwargs).get(ccd)
        if combined is None:
            continue
        rows = [{k: v[i].copy() for k,v in combined.items()} for i in range(len(combined['wave']))]
        def is_new(w):
            a,b = np.nanmin(w), np.nanmax(w)
            for row in rows:
                c,d = np.nanmin(row['wave']),np.nanmax(row['wave'])
                if min(b,d)-max(a,c) >= .5*min(b-a,d-c):
                    return False
            return True
        for exp in aligned:
            if exp == ref or ccd not in aligned[exp]:
                continue
            if not any(is_new(w) for w in aligned[exp][ccd]['wave']):
                continue
            other = coadd_aligned_spectra(aligned, coverage, exp, ccds=(ccd,), **kwargs).get(ccd)
            if other is None:
                continue
            for i,w in enumerate(other['wave']):
                if is_new(w):
                    rows.append({k:v[i].copy() for k,v in other.items()})
        rows.sort(key=lambda r: np.nanmedian(r['wave']))
        if not rows:
            continue
        width = max(len(row['wave']) for row in rows)
        result[ccd] = {k:np.array([np.pad(row[k],(0,width-len(row[k])),constant_values=0 if k in {'nexp','nreject','experimental'} else np.nan) for row in rows]) for k in combined}
    return result


def save_coadd_to_fits(coadd, output_dir, prefix="coadd_hires", rv_results=None, loa_match=None, rv_detail=None, rv_report_file=None):
    output_dir = Path(output_dir).expanduser()
    output_dir.mkdir(parents=True, exist_ok=True)

    for ccd in coadd:
        outfile = output_dir / f"{prefix}_{ccd}.fits"

        hdr0 = fits.Header()
        hdr0['CCD'] = ccd
        hdr0['PRODUCT'] = 'HIRES MAKEE coadd'
        hdr0['RV_MODE'] = (rv_detail or {}).get('mode', 'legacy')
        hdr0['NORDER'] = coadd[ccd]['flux'].shape[0]
        hdr0['NPIX'] = coadd[ccd]['flux'].shape[1]
        hdr0['EDGEXTR'] = bool(np.any(coadd[ccd].get('experimental', False)))
        if hdr0['EDGEXTR']:
            hdr0['EDGEWAVE'] = 'EXTRAPOLATED'
            hdr0.add_history('Experimental wavelength provenance is specified in individual input EDGEWAVE headers.')
            hdr0.add_history('Experimental direct-aperture pixels identified in EXPERIMENTAL extension; arc extrapolation is not a measured precision.')
        hdr0['WAVE_SYS'] = 'AIR'
        hdr0['WAVE_ORG'] = 'VAC->AIR'
        hdr0['RESTFRM'] = (True, 'Coadd wavelengths already in rest frame')

        add_rv_metadata_to_header(
            hdr0,
            rv_results=rv_results,
            loa_match=loa_match,
            rv_detail=rv_detail,
            rv_report_file=rv_report_file,
        )

        hdul = fits.HDUList(
            [
                fits.PrimaryHDU(header=hdr0),
                fits.ImageHDU(data=coadd[ccd]['wave'], name='WAVE'),
                fits.ImageHDU(data=coadd[ccd]['flux'], name='FLUX'),
                fits.ImageHDU(data=coadd[ccd]['err'], name='ERR'),
                fits.ImageHDU(data=coadd[ccd]['flat'], name='FLAT'),
                fits.ImageHDU(data=coadd[ccd]['nexp'], name='NEXP'),
                fits.ImageHDU(data=coadd[ccd].get('nreject', np.zeros_like(coadd[ccd]['nexp'])), name='NREJECT'),
                fits.ImageHDU(data=coadd[ccd].get('experimental', np.zeros_like(coadd[ccd]['nexp'], dtype=np.uint8)), name='EXPERIMENTAL'),
            ]
        )
        hdul.writeto(outfile, overwrite=True)
        print(f"Saved: {outfile}")


def merge_orders_in_coadd(coadd, ccds=("ccd1", "ccd2", "ccd3"), edge_trim=EDGE_TRIM):
    merged = {}

    for ccd in ccds:
        if ccd not in coadd:
            continue

        wave2d = coadd[ccd]["wave"]
        flux2d = coadd[ccd]["flux"]
        err2d = coadd[ccd]["err"]

        all_wave = []
        all_flux = []
        all_ivar = []

        for iord in range(wave2d.shape[0]):
            wave = wave2d[iord].copy()
            flux = flux2d[iord].copy()
            err = err2d[iord].copy()

            trim_order_edges_inplace(wave, flux, err, edge_trim=edge_trim)

            good = np.isfinite(wave) & np.isfinite(flux) & np.isfinite(err) & (err > 0)
            if np.sum(good) == 0:
                continue

            ivar = 1.0 / (err[good] ** 2)
            all_wave.append(wave[good])
            all_flux.append(flux[good])
            all_ivar.append(ivar)

        if len(all_wave) == 0:
            continue

        all_wave = np.concatenate(all_wave)
        all_flux = np.concatenate(all_flux)
        all_ivar = np.concatenate(all_ivar)

        sort_idx = np.argsort(all_wave)
        all_wave = all_wave[sort_idx]
        all_flux = all_flux[sort_idx]
        all_ivar = all_ivar[sort_idx]

        wave_key = np.round(all_wave, decimals=6)

        uniq_wave = []
        uniq_flux = []
        uniq_err = []
        uniq_ncontrib = []

        start = 0
        n = len(wave_key)

        while start < n:
            end = start + 1
            while end < n and wave_key[end] == wave_key[start]:
                end += 1

            w = all_wave[start:end]
            f = all_flux[start:end]
            iv = all_ivar[start:end]

            uniq_wave.append(np.average(w, weights=iv))
            uniq_flux.append(np.average(f, weights=iv))
            uniq_err.append(np.sqrt(1.0 / np.sum(iv)))
            uniq_ncontrib.append(len(w))

            start = end

        merged[ccd] = {
            "wave": np.array(uniq_wave),
            "flux": np.array(uniq_flux),
            "err": np.array(uniq_err),
            "ncontrib": np.array(uniq_ncontrib, dtype=int),
        }

    return merged

def plot_merged_ccds(
    merged,
    output_path,
    smooth=None,
):
    import matplotlib.pyplot as plt
    from scipy.ndimage import median_filter

    # líneas en reposo (aire)
    lines = {
        "CaII K": [3933.66],
        "Fe I": [4045.81],
        "Mg I": [5167.37, 5172.68, 5183.60],
        "Na I": [5889.95, 5895.92],
    }

    fig, axes = plt.subplots(3, 1, figsize=(14, 9), sharex=False)

    ccd_list = ["ccd1", "ccd2", "ccd3"]

    colors = {
        "ccd1": "navy",
        "ccd2": "darkgreen",
        "ccd3": "firebrick",
    }

    for ax, ccd in zip(axes, ccd_list):

        if ccd not in merged:
            ax.set_visible(False)
            continue

        wave = merged[ccd]["wave"]
        flux = merged[ccd]["flux"]

        good = np.isfinite(wave) & np.isfinite(flux)
        wave = wave[good]
        flux = flux[good]

        if smooth is not None:
            flux = median_filter(flux, size=smooth)

        ax.plot(
            wave,
            flux,
            color=colors.get(ccd, "k"),
            lw=0.7,
        )

        # marcar líneas
        wmin, wmax = np.nanmin(wave), np.nanmax(wave)

        for label, wlist in lines.items():
            for w0 in wlist:
                if w0 > wmin and w0 < wmax:
                    ax.axvline(
                        w0,
                        color="k",
                        linestyle="--",
                        alpha=0.6,
                        lw=0.8,
                    )

        ax.set_xlim(wmin, wmax)
        ax.set_ylabel("Flux")
        ax.set_title(ccd)
        ax.grid(alpha=0.2)

    axes[-1].set_xlabel("Wavelength (Å, air, rest frame)")

    plt.tight_layout()
    plt.savefig(output_path, dpi=150)
    plt.close()

    
def save_merged_to_fits(merged, output_dir, prefix="merged_hires", rv_results=None, loa_match=None, rv_detail=None, rv_report_file=None):
    output_dir = Path(output_dir).expanduser()
    output_dir.mkdir(parents=True, exist_ok=True)

    for ccd in merged:
        outfile = output_dir / f"{prefix}_{ccd}.fits"

        hdu0 = fits.PrimaryHDU()
        hdu0.header['CCD'] = ccd
        hdu0.header['PRODUCT'] = 'HIRES MAKEE merged 1D spectrum'
        hdu0.header['WAVE_SYS'] = 'AIR'
        hdu0.header['WAVE_ORG'] = 'VAC->AIR'
        hdu0.header['RESTFRM'] = (True, 'Merged wavelengths already in rest frame')
        add_rv_metadata_to_header(
            hdu0.header,
            rv_results=rv_results,
            loa_match=loa_match,
            rv_detail=rv_detail,
            rv_report_file=rv_report_file,
        )

        hdu1 = fits.BinTableHDU.from_columns(
            [
                fits.Column(name='WAVE', format='D', array=merged[ccd]['wave']),
                fits.Column(name='FLUX', format='D', array=merged[ccd]['flux']),
                fits.Column(name='ERR', format='D', array=merged[ccd]['err']),
                fits.Column(name='NCONTRIB', format='J', array=merged[ccd]['ncontrib']),
            ],
            name='MERGED',
        )

        fits.HDUList([hdu0, hdu1]).writeto(outfile, overwrite=True)
        print(f"Saved: {outfile}")

def vacuum_to_air(w):
    """Convert vacuum to air (Edlén approximation)."""
    s2 = (1e4 / w) ** 2
    n = 1 + 5.792105e-2 / (238.0185 - s2) + 1.67917e-3 / (57.362 - s2)
    return w / n


def load_ascii_template(filepath):
    data = []

    with open(filepath, "r") as f:
        for line in f:
            if line.strip() == "":
                continue
            if line.startswith("#"):
                continue

            parts = line.split()

            # intentar parsear floats
            try:
                nums = [float(p) for p in parts]
            except ValueError:
                continue

            if len(nums) >= 2:
                data.append(nums[:2])

    data = np.array(data)

    f = data[:, 1]
    w = data[:, 0]

    return w, f

def normalize_local(w, f, degree=2):
    good = np.isfinite(w) & np.isfinite(f)
    if np.sum(good) < 50:
        return f

    p = np.polyfit(w[good], f[good], degree)
    cont = np.polyval(p, w)

    cont[cont <= 0] = np.nan
    return f / cont


def measure_rv_ccf(w_obs, f_obs, w_tpl, f_tpl):
    from scipy.interpolate import interp1d
    from scipy.signal import correlate

    w_obs = np.asarray(w_obs, dtype=float)
    f_obs = np.asarray(f_obs, dtype=float)
    w_tpl = np.asarray(w_tpl, dtype=float)
    f_tpl = np.asarray(f_tpl, dtype=float)

    good_obs = np.isfinite(w_obs) & np.isfinite(f_obs) & (w_obs > 0)
    good_tpl = np.isfinite(w_tpl) & np.isfinite(f_tpl) & (w_tpl > 0)
    w_obs = w_obs[good_obs]
    f_obs = f_obs[good_obs]
    w_tpl = w_tpl[good_tpl]
    f_tpl = f_tpl[good_tpl]

    if w_obs.size < 4 or w_tpl.size < 4:
        return np.nan

    # log-lambda grid
    logw = np.log(w_obs)
    dlog = np.nanmedian(np.diff(logw))
    if not np.isfinite(dlog) or dlog <= 0:
        return np.nan
    logw_grid = np.arange(logw.min(), logw.max(), dlog)
    if logw_grid.size < 4:
        return np.nan

    interp_obs = interp1d(logw, f_obs, bounds_error=False, fill_value=np.nan)
    interp_tpl = interp1d(np.log(w_tpl), f_tpl, bounds_error=False, fill_value=np.nan)

    f1 = interp_obs(logw_grid)
    f2 = interp_tpl(logw_grid)

    good = np.isfinite(f1) & np.isfinite(f2)
    f1 = f1[good]
    f2 = f2[good]
    if f1.size < 4 or f2.size < 4:
        return np.nan

    # remove mean
    mean1 = np.nanmean(f1)
    mean2 = np.nanmean(f2)
    if not np.isfinite(mean1) or not np.isfinite(mean2):
        return np.nan
    f1 -= mean1
    f2 -= mean2

    corr = correlate(f1, f2, mode="full")
    if corr.size == 0 or not np.any(np.isfinite(corr)):
        return np.nan
    lags = np.arange(-len(f1)+1, len(f1))

    velocity = lags * dlog * 299792.458
    usable = np.abs(velocity) <= 1000.0
    if not usable.any() or np.std(f1) == 0 or np.std(f2) == 0:
        return np.nan
    lag = lags[np.argmax(np.where(usable, corr, -np.inf))]

    c = 299792.458  # km/s
    rv = lag * dlog * c

    return rv


def build_merged_from_single_exposure(exp_payload, ccds=('ccd1', 'ccd2', 'ccd3')):
    pseudo_coadd = {}
    for ccd in ccds:
        if ccd not in exp_payload:
            continue
        pseudo_coadd[ccd] = {
            'wave': exp_payload[ccd]['wave'].copy(),
            'flux': exp_payload[ccd]['flux'].copy(),
            'err': exp_payload[ccd]['err'].copy(),
        }
    return merge_orders_in_coadd(pseudo_coadd, ccds=tuple(pseudo_coadd.keys()), edge_trim=EDGE_TRIM)


def measure_single_ccd_rv_from_merged(merged_ccd, template_dir, template_file, regions):
    w = np.asarray(merged_ccd['wave'], dtype=float)
    f = np.asarray(merged_ccd['flux'], dtype=float)
    w_air = vacuum_to_air(w)
    tpl_path = Path(template_dir) / template_file
    w_tpl_all, f_tpl_all = load_ascii_template(tpl_path)

    if isinstance(regions, tuple) and len(regions) == 2 and not isinstance(regions[0], (list, tuple)):
        region_list = [regions]
    else:
        region_list = list(regions)

    obs_segments_w = []
    obs_segments_f = []
    tpl_segments_w = []
    tpl_segments_f = []
    total_pix = 0

    for wmin, wmax in region_list:
        obs_mask = (w_air > wmin) & (w_air < wmax) & np.isfinite(f)
        tpl_mask = (w_tpl_all > wmin) & (w_tpl_all < wmax) & np.isfinite(f_tpl_all)
        n_obs = int(np.count_nonzero(obs_mask))
        n_tpl = int(np.count_nonzero(tpl_mask))
        if n_obs < 100 or n_tpl < 100:
            continue

        w_obs_seg = w_air[obs_mask]
        f_obs_seg = normalize_local(w_obs_seg, f[obs_mask])
        w_tpl_seg = w_tpl_all[tpl_mask]
        f_tpl_seg = normalize_local(w_tpl_seg, f_tpl_all[tpl_mask])

        obs_segments_w.append(w_obs_seg)
        obs_segments_f.append(f_obs_seg)
        tpl_segments_w.append(w_tpl_seg)
        tpl_segments_f.append(f_tpl_seg)
        total_pix += n_obs

    if not obs_segments_w:
        return None, total_pix

    w_obs = np.concatenate(obs_segments_w)
    f_obs = np.concatenate(obs_segments_f)
    w_tpl = np.concatenate(tpl_segments_w)
    f_tpl = np.concatenate(tpl_segments_f)

    obs_order = np.argsort(w_obs)
    tpl_order = np.argsort(w_tpl)
    w_obs = w_obs[obs_order]
    f_obs = f_obs[obs_order]
    w_tpl = w_tpl[tpl_order]
    f_tpl = f_tpl[tpl_order]

    rv = measure_rv_ccf(w_obs, f_obs, w_tpl, f_tpl)
    return float(rv), total_pix


def choose_ccd1_rv(primary_rv, secondary_rv, loa_vrad, compat_threshold=15.0, prefer_primary=True):
    if primary_rv is None and secondary_rv is None:
        return None, 'missing', 'missing'
    if primary_rv is not None and secondary_rv is None:
        return primary_rv, 'primary', 'primary_only'
    if secondary_rv is not None and primary_rv is None:
        return secondary_rv, 'secondary', 'secondary_only'

    diff_pair = abs(primary_rv - secondary_rv)
    diff_primary_loa = abs(primary_rv - loa_vrad) if loa_vrad is not None else np.inf
    diff_secondary_loa = abs(secondary_rv - loa_vrad) if loa_vrad is not None else np.inf

    if (
        loa_vrad is not None
        and diff_pair <= compat_threshold
        and diff_primary_loa <= compat_threshold
        and diff_secondary_loa <= compat_threshold
    ):
        if prefer_primary:
            return primary_rv, 'primary', 'all_compatible_prefer_primary'
        return secondary_rv, 'secondary', 'all_compatible_prefer_secondary'

    if loa_vrad is not None:
        if diff_primary_loa <= diff_secondary_loa:
            return primary_rv, 'primary', 'closest_to_loa_primary'
        return secondary_rv, 'secondary', 'closest_to_loa_secondary'

    if prefer_primary:
        return primary_rv, 'primary', 'no_loa_prefer_primary'
    return secondary_rv, 'secondary', 'no_loa_prefer_secondary'


def choose_nonblue_rv(primary_rv, secondary_rv, anchor_rv, fallback_threshold=15.0):
    if anchor_rv is None:
        if primary_rv is not None:
            return primary_rv, 'primary', 'no_anchor_primary'
        if secondary_rv is not None:
            return secondary_rv, 'secondary', 'no_anchor_secondary'
        return None, 'missing', 'missing'

    candidates = []
    if primary_rv is not None:
        candidates.append(('primary', primary_rv, abs(primary_rv - anchor_rv)))
    if secondary_rv is not None:
        candidates.append(('secondary', secondary_rv, abs(secondary_rv - anchor_rv)))
    if not candidates:
        return anchor_rv, 'anchor', 'inherit_anchor_missing'

    candidates.sort(key=lambda item: (item[2], 0 if item[0] == 'primary' else 1))
    source, rv, delta = candidates[0]
    if delta <= fallback_threshold:
        return rv, source, f'closest_to_anchor_{source}'
    return anchor_rv, 'anchor', f'inherit_anchor_{source}_delta_{delta:.2f}'


def measure_individual_rv_candidates(aligned, ref_exp, config, loa_match=None):
    primary_name, primary_dir, primary_files = resolve_template_spec(config)
    secondary_name, secondary_dir, secondary_files = resolve_template_spec(
        config,
        preset_key='rv_secondary_template_preset',
        dir_key='rv_secondary_template_dir',
    )
    detail = {
        'reference_exposure': ref_exp,
        'primary_name': primary_name,
        'secondary_name': secondary_name,
        'primary_dir': primary_dir,
        'secondary_dir': secondary_dir,
        'loa_vrad': None if loa_match is None else float(loa_match['vrad']),
        'loa_sep_arcsec': None if loa_match is None else float(loa_match['sep_arcsec']),
        'regions': dict(RV_REGIONS),
        'exposure_order': sorted(aligned.keys()),
        'exposures': {},
    }
    for exp in detail['exposure_order']:
        detail['exposures'][exp] = {}
        # Optional RV-only order selection; science coaddition retains all orders.
        rv_payload = dict(aligned[exp])
        selected_orders = {}
        for arm, line_air in config.get('rv_reddest_order_containing', {}).items():
            if arm not in rv_payload:
                continue
            data = rv_payload[arm]
            waves_air = vacuum_to_air(np.asarray(data['wave']))
            candidates = [i for i, w in enumerate(waves_air)
                          if np.any(np.isfinite(w)) and np.nanmin(w) <= float(line_air) <= np.nanmax(w)]
            if not candidates:
                raise ValueError(f'{exp} {arm}: no order contains {line_air} air Angstrom')
            idx = max(candidates, key=lambda i: np.nanmedian(waves_air[i]))
            rv_payload[arm] = {k: np.asarray(data[k])[idx:idx+1].copy() for k in ('wave', 'flux', 'err')}
            selected_orders[arm] = dict(index_zero_based=int(idx), line_air=float(line_air),
                                       min_air=float(np.nanmin(waves_air[idx])), max_air=float(np.nanmax(waves_air[idx])))
        merged = build_merged_from_single_exposure(rv_payload, ccds=tuple(config['ccds']))
        for ccd in config['ccds']:
            info = {
                'primary_rv': None,
                'secondary_rv': None,
                'primary_npix': 0,
                'secondary_npix': 0,
                'chosen_rv': None,
                'chosen_source': 'missing',
                'decision': 'missing',
                'anchor_rv': None,
            }
            if ccd in merged and ccd in RV_REGIONS:
                regions = RV_REGIONS[ccd]
                primary_rv, primary_npix = measure_single_ccd_rv_from_merged(
                    merged[ccd], primary_dir, primary_files[ccd], regions
                )
                secondary_rv, secondary_npix = measure_single_ccd_rv_from_merged(
                    merged[ccd], secondary_dir, secondary_files[ccd], regions
                )
                info['primary_rv'] = primary_rv
                info['secondary_rv'] = secondary_rv
                info['primary_npix'] = primary_npix
                info['secondary_npix'] = secondary_npix
            if ccd in selected_orders:
                info['rv_selected_order'] = selected_orders[ccd]
            detail['exposures'][exp][ccd] = info
    return detail


def select_individual_rvs(rv_detail, config):
    if config.get('rv_selection_policy') == 'per_ccd_ccf' and not config.get('rv_independent_ccds', False):
        from hires_ccf_policy import select
        return select(rv_detail, config)
    if config.get('rv_independent_ccds', False):
        # Each arm must supply its own CCF measurement. Never inherit an anchor.
        tolerance = float(config.get('rv_ccd_fallback_threshold', 15.0))
        for exposure in rv_detail['exposures'].values():
            for info in exposure.values():
                primary, secondary = info.get('primary_rv'), info.get('secondary_rv')
                has_primary = primary is not None and np.isfinite(primary)
                has_secondary = secondary is not None and np.isfinite(secondary)
                disagreement = has_primary and has_secondary and abs(primary-secondary) > tolerance
                if disagreement or not (has_primary or has_secondary):
                    info.update(chosen_rv=None, chosen_source='excluded', decision='independent_ccd_template_disagreement' if disagreement else 'independent_ccd_no_measurement', anchor_rv=None)
                else:
                    info.update(chosen_rv=float(primary if has_primary else secondary), chosen_source='primary_ccf_own_ccd' if has_primary else 'secondary_ccf_own_ccd', decision='independent_ccd_ccf', anchor_rv=None)
        rv_detail['independent_ccds'] = True
        return rv_detail
    loa_vrad = rv_detail.get('loa_vrad')
    compat_threshold = float(config.get('rv_loa_compat_threshold', 15.0))
    fallback_threshold = float(config.get('rv_ccd_fallback_threshold', 15.0))

    def exposure_has_reasonable_loa_match(exp_payload):
        if loa_vrad is None:
            return True
        deltas = []
        for ccd in ('ccd1', 'ccd2', 'ccd3'):
            info = exp_payload.get(ccd, {})
            for key in ('primary_rv', 'secondary_rv'):
                rv = info.get(key)
                if rv is None or not np.isfinite(rv):
                    continue
                deltas.append(abs(float(rv) - float(loa_vrad)))
        if not deltas:
            return False
        return min(deltas) <= compat_threshold

    ccd1_values = []
    exposure_quality = {}
    good_exposures = []

    for exp in rv_detail['exposure_order']:
        info = rv_detail['exposures'][exp].get('ccd1', {})
        chosen, source, reason = choose_ccd1_rv(
            info.get('primary_rv'),
            info.get('secondary_rv'),
            loa_vrad,
            compat_threshold=compat_threshold,
            prefer_primary=True,
        )
        info['chosen_rv'] = chosen
        info['chosen_source'] = source
        info['decision'] = reason

        is_reasonable = exposure_has_reasonable_loa_match(rv_detail['exposures'][exp])
        exposure_quality[exp] = is_reasonable
        if is_reasonable and chosen is not None and np.isfinite(chosen):
            ccd1_values.append(float(chosen))
            good_exposures.append(exp)

    global_ccd1_median = float(np.median(ccd1_values)) if ccd1_values else None
    rv_detail['global_ccd1_median'] = global_ccd1_median
    rv_detail['good_rv_exposures'] = list(good_exposures)
    rv_detail['bad_rv_exposures'] = [exp for exp in rv_detail['exposure_order'] if not exposure_quality.get(exp, True)]

    donor_exp = None
    donor_rv = global_ccd1_median
    if good_exposures and loa_vrad is not None:
        def donor_score(exp):
            chosen = rv_detail['exposures'][exp].get('ccd1', {}).get('chosen_rv')
            if chosen is None or not np.isfinite(chosen):
                return np.inf
            return abs(float(chosen) - float(loa_vrad))
        donor_exp = min(good_exposures, key=donor_score)
        donor_rv = rv_detail['exposures'][donor_exp].get('ccd1', {}).get('chosen_rv')
    elif good_exposures:
        donor_exp = good_exposures[0]
        donor_rv = rv_detail['exposures'][donor_exp].get('ccd1', {}).get('chosen_rv')

    rv_detail['rv_donor_exposure'] = donor_exp
    rv_detail['rv_donor_value'] = donor_rv

    for exp in rv_detail['exposure_order']:
        info = rv_detail['exposures'][exp].get('ccd1', {})
        if not exposure_quality.get(exp, True) and donor_rv is not None and np.isfinite(donor_rv):
            info['chosen_rv'] = float(donor_rv)
            info['chosen_source'] = 'donor'
            if donor_exp:
                info['decision'] = f'inherit_good_exposure_{donor_exp}'
            else:
                info['decision'] = 'inherit_good_exposure'
        elif info.get('chosen_rv') is None and global_ccd1_median is not None:
            info['chosen_rv'] = global_ccd1_median
            info['chosen_source'] = 'anchor'
            info['decision'] = 'inherit_global_ccd1_median'

    for exp in rv_detail['exposure_order']:
        ccd1_anchor = rv_detail['exposures'][exp].get('ccd1', {}).get('chosen_rv')
        for ccd in ('ccd2', 'ccd3'):
            if ccd not in rv_detail['exposures'][exp]:
                continue
            info = rv_detail['exposures'][exp][ccd]
            info['anchor_rv'] = ccd1_anchor
            if not exposure_quality.get(exp, True) and ccd1_anchor is not None and np.isfinite(ccd1_anchor):
                info['chosen_rv'] = float(ccd1_anchor)
                info['chosen_source'] = 'anchor'
                if donor_exp:
                    info['decision'] = f'inherit_bad_exposure_anchor_{donor_exp}'
                else:
                    info['decision'] = 'inherit_bad_exposure_anchor'
                continue
            chosen, source, reason = choose_nonblue_rv(
                info.get('primary_rv'),
                info.get('secondary_rv'),
                ccd1_anchor,
                fallback_threshold=fallback_threshold,
            )
            info['chosen_rv'] = chosen
            info['chosen_source'] = source
            info['decision'] = reason

    if bool(config.get('rv_force_ccd1_from_ccd2', False)):
        for exp in rv_detail['exposure_order']:
            ccd1_info = rv_detail['exposures'][exp].get('ccd1')
            ccd2_info = rv_detail['exposures'][exp].get('ccd2')
            if not ccd1_info or not ccd2_info:
                continue
            forced_rv = ccd2_info.get('chosen_rv')
            if forced_rv is None or not np.isfinite(forced_rv):
                continue
            ccd1_info['chosen_rv'] = float(forced_rv)
            ccd1_info['chosen_source'] = 'ccd2_forced'
            ccd1_info['decision'] = 'force_ccd1_from_ccd2'
            for ccd in ('ccd2', 'ccd3'):
                info = rv_detail['exposures'][exp].get(ccd)
                if not info:
                    continue
                info['anchor_rv'] = float(forced_rv)
                if ccd == 'ccd3':
                    info['chosen_rv'] = float(forced_rv)
                    info['chosen_source'] = 'anchor'
                    info['decision'] = 'inherit_forced_ccd1_anchor'

        forced_values = []
        for exp in rv_detail['exposure_order']:
            forced = rv_detail['exposures'][exp].get('ccd1', {}).get('chosen_rv')
            if forced is not None and np.isfinite(forced):
                forced_values.append(float(forced))
        if forced_values:
            rv_detail['global_ccd1_median'] = float(np.median(forced_values))
            rv_detail['rv_donor_value'] = rv_detail['global_ccd1_median']

    return rv_detail


def apply_nightly_mean_overrides(rv_detail, overrides):
    """Adopt explicitly requested nightly donor means, retaining measured RVs."""
    planned = {}
    for exp, spec in overrides.items():
        donors = spec['donors']
        if not donors or len(set(donors)) != len(donors) or any(d in overrides for d in donors):
            raise ValueError('Nightly RV donors must be unique and exclude all overridden exposures')
        values = []
        for donor in donors:
            value = rv_detail['exposures'][donor][spec.get('ccd', 'ccd1')].get('chosen_rv')
            if value is None or not np.isfinite(value):
                raise ValueError(f'Nightly RV donor has no accepted measurement: {donor}')
            values.append(float(value))
        planned[exp] = dict(night=spec['night'], donors=donors, donor_rvs=values,
                            mean=float(np.mean(values)),
                            dispersion=float(np.std(values, ddof=1)) if len(values)>1 else None)
    for exp, record in planned.items():
        for info in rv_detail['exposures'][exp].values():
            info['before_nightly_override'] = dict(info)
            info.update(chosen_rv=record['mean'], anchor_rv=record['mean'],
                        chosen_source='user_nightly_mean',
                        decision=f"accepted_user_nightly_mean_{record['night']}")
    rv_detail['nightly_mean_overrides'] = planned
    return rv_detail


def summarize_rv_results(rv_detail):
    results = {}
    for ccd in ('ccd1', 'ccd2', 'ccd3'):
        values = []
        for exp in rv_detail.get('exposure_order', []):
            chosen = rv_detail.get('exposures', {}).get(exp, {}).get(ccd, {}).get('chosen_rv')
            if chosen is not None and np.isfinite(chosen):
                values.append(float(chosen))
        if values:
            results[ccd] = float(np.median(values))
    return results


def write_rv_strategy_report(rv_detail, output_dir, run_name):
    output_dir = Path(output_dir).expanduser()
    txt_path = output_dir / f'{run_name}_rv_strategy.txt'

    with txt_path.open('w') as f:
        f.write(f'RV strategy report for {run_name}\n')
        f.write(f"Reference exposure by S/N: {rv_detail.get('reference_exposure', '')}\n")
        f.write(f"Primary template: {rv_detail.get('primary_name', '')}\n")
        f.write(f"Secondary template: {rv_detail.get('secondary_name', '')}\n")
        if rv_detail.get('strategy_note'):
            f.write(f"Target-specific strategy: {rv_detail['strategy_note']}\n")
        if rv_detail.get('loa_override'):
            record = rv_detail['loa_override']
            f.write(f"Explicit user LOA override: {record['rv']:.8f} km/s applied to all exposures/CCDs; catalogue {record['catalog']}; TARGETID {record['targetid']}; match {record['sep_arcsec']:.3f} arcsec. Reason: {record['reason']}. CCF values below are retained diagnostics, not applied RVs.\n")
        for ccd, regions in rv_detail.get('regions', {}).items():
            f.write(f"RV windows {ccd} (air Angstrom): {regions}\n")
        for exp, record in rv_detail.get('nightly_mean_overrides', {}).items():
            f.write(f"User-approved nightly mean: {exp}; UTC night {record['night']}; "
                    f"adopted RV={record['mean']:.6f} km/s; donor dispersion={record['dispersion']} km/s; "
                    f"donors={', '.join(record['donors'])}. Accepted for coaddition; not an independent RV measurement.\n")
        if rv_detail.get('loa_vrad') is not None:
            f.write(
                f"LOA VRAD: {rv_detail['loa_vrad']:.2f} km/s"
                f" at {rv_detail.get('loa_sep_arcsec', np.nan):.2f} arcsec\n"
            )
        if rv_detail.get('global_ccd1_median') is not None:
            f.write(f"Global CCD1 median: {rv_detail['global_ccd1_median']:.2f} km/s\n")
        if rv_detail.get('rv_donor_exposure'):
            f.write(
                f"RV donor exposure: {rv_detail['rv_donor_exposure']}"
                f" ({rv_detail.get('rv_donor_value', np.nan):.2f} km/s)\n"
            )
        bad_exps = rv_detail.get('bad_rv_exposures', [])
        if bad_exps:
            f.write(f"Bad RV exposures: {', '.join(bad_exps)}\n")
        f.write(f"RV mode: {rv_detail.get('mode', 'unspecified')}; selection: {rv_detail.get('selection_policy', 'legacy')}\n")
        f.write('\nMeasured template RVs and applied RV per exposure and CCD\n')
        for exp in rv_detail['exposure_order']:
            f.write(f'{exp}\n')
            for ccd in ('ccd1', 'ccd2', 'ccd3'):
                info = rv_detail['exposures'].get(exp, {}).get(ccd)
                if info is None:
                    f.write(f'  {ccd}: missing\n')
                    continue
                absent = 'not_requested' if info.get('measurement_status') == 'not_requested' else 'missing'
                primary_txt = absent if info.get('primary_rv') is None else f"{info['primary_rv']:.2f}"
                secondary_txt = absent if info.get('secondary_rv') is None else f"{info['secondary_rv']:.2f}"
                chosen_txt = 'missing' if info.get('chosen_rv') is None else f"{info['chosen_rv']:.2f}"
                f.write(
                    f"  {ccd}: primary={primary_txt}, secondary={secondary_txt}, applied={chosen_txt} km/s [{info.get('chosen_source', 'unknown')}] "
                    f"({info.get('decision', 'n/a')})"
                    + (f"; local_measurement={info['measurement_status']}; flags={info.get('measurement_flags', [])}" if 'measurement_status' in info else '') + '\n'
                )

    rv_detail.pop('report_csv', None)
    rv_detail['report_txt'] = str(txt_path)
    return txt_path


def apply_individual_rv_corrections_to_aligned(aligned, rv_detail):
    c_kms = 299792.458
    corrected = {}
    for exp, exp_payload in aligned.items():
        corrected[exp] = {}
        for ccd, payload in exp_payload.items():
            chosen_rv = rv_detail.get('exposures', {}).get(exp, {}).get(ccd, {}).get('chosen_rv')
            if chosen_rv is None or not np.isfinite(chosen_rv):
                continue
            wave_rest_vac = payload['wave'] / (1.0 + float(chosen_rv) / c_kms)
            corrected[exp][ccd] = {
                'wave': vacuum_to_air(wave_rest_vac),
                'flux': payload['flux'].copy(),
                'err': payload['err'].copy(),
                'flat': payload['flat'].copy(),
                'applied_shift': payload.get('applied_shift', 0),
                'applied_rv': float(chosen_rv),
                'experimental_orders': payload.get('experimental_orders', []),
            }
    return corrected


def measure_rv_from_merged(merged, template_dir):
    results = {}

    regions = {
        "ccd1": (4200, 4350, "desi_1917_blue.asc"),
        "ccd2": (5140, 5215, "desi_1917_green.asc"),
        "ccd3": (6600, 7000, "desi_1917_red.asc"),
    }
#    regions = {
#        "ccd1": (4200, 4350, "dGY29057_blue.asc"),
#        "ccd2": (5140, 5215, "dGY29057_green.asc"),
#        "ccd3": (6600, 7000, "dGY29057_red.asc"),
#    }

    for ccd in regions:

        if ccd not in merged:
            continue

        w = merged[ccd]["wave"]
        f = merged[ccd]["flux"]

        # vacuum → air
        w_air = vacuum_to_air(w)

        wmin, wmax, fname = regions[ccd]

        mask = (w_air > wmin) & (w_air < wmax) & np.isfinite(f)
        if np.sum(mask) < 200:
            print(f"{ccd}: not enough data")
            continue

        w_obs = w_air[mask]
        f_obs = f[mask]

        tpl_path = Path(template_dir) / fname
        w_tpl, f_tpl = load_ascii_template(tpl_path)

        # normalize both
        f_obs = normalize_local(w_obs, f_obs)
        f_tpl = normalize_local(w_tpl, f_tpl)

        rv = measure_rv_ccf(w_obs, f_obs, w_tpl, f_tpl)

        results[ccd] = rv
        print(f"{ccd}: RV = {rv:.2f} km/s")

    # promedio robusto
    if len(results) > 0:
        rv_med = np.median(list(results.values()))
        print(f"\nFinal RV (median): {rv_med:.2f} km/s")
        # =====================================
        # OUTLIER CONTROL FOR CCD2 (use CCD1)
        # =====================================
        if "ccd2" in results and "ccd1" in results:

            rv2 = results["ccd2"]
            rv1 = results["ccd1"]

            if np.abs(rv2 - rv1) > 10.0:
                print(
                    f"WARNING: CCD2 RV ({rv2:.2f}) deviates >10 km/s from CCD1 ({rv1:.2f})"
                )
                print("→ Replacing CCD2 RV with CCD1 value")

                results["ccd2"] = rv1
         
 
        # =====================================
        # OUTLIER CONTROL FOR CCD3
        # =====================================
        if "ccd3" in results and len(results) >= 2:
            
            rvs = np.array(list(results.values()))
            med = np.median(rvs)
            
            rv3 = results["ccd3"]

            if np.abs(rv3 - med) > 10.0:
                print(
                    f"WARNING: CCD3 RV ({rv3:.2f}) deviates >10 km/s from median ({med:.2f})"
                )
                print("→ Replacing CCD3 RV with median")

                results["ccd3"] = med
        
         
    return results

def apply_rv_correction(merged, rv_results):
    c = 299792.458  # km/s

    corrected = {}

    for ccd in merged:

        if ccd not in rv_results:
            continue

        rv = rv_results[ccd]

        w = merged[ccd]["wave"]
        f = merged[ccd]["flux"]
        e = merged[ccd]["err"]

        # vacío → aire
        w_air = vacuum_to_air(w)

        # shift a reposo
        w_rest = w_air / (1.0 + rv / c)

        corrected[ccd] = {
            "wave": w_rest,
            "flux": f.copy(),
            "err": e.copy(),
            "ncontrib": merged[ccd]["ncontrib"],
        }

        print(f"{ccd}: RV applied = {rv:.2f} km/s")

    return corrected
# =========================
# MAIN
# =========================
def main(config=None) -> None:
    config = build_config(**(config or {}))
    apply_runtime_config(config)
    if config.get('rv_regions') is not None:
        global RV_REGIONS
        RV_REGIONS = config['rv_regions']

    base_path = Path(config['base_path']).expanduser()
    dates = list(config['dates'])
    ccds = list(config['ccds'])
    output_dir = Path(config['output_dir']).expanduser()
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / 'handle_config_used.json').write_text(json.dumps(config, indent=2, default=lambda x: sorted(x) if isinstance(x, set) else str(x)))
    (output_dir / 'handle_source_sha256.txt').write_text(hashlib.sha256(Path(__file__).read_bytes()).hexdigest()+'\n')

    data = inspect_makee_tree(base_path, dates, ccds)
    if config.get('allowed_base_exposures'):
        data = filter_tree_to_allowed_exposures(data, config['allowed_base_exposures'])

    spectra = load_all_spectra(data)
    target_label = config.get('target_label', '')
    if not spectra:
        label = target_label or base_path.name or 'target'
        raise RuntimeError(f'No se encontraron exposiciones para {label} en {base_path}')

    coverage = build_order_coverage_table(spectra)

    ref_exp = str(config.get('reference_exposure', '')).strip()
    if not ref_exp:
        ref_exp = choose_reference_exposure_by_snr(spectra)
        print(f'[INFO] Auto-selected reference exposure by S/N: {ref_exp}')
    elif ref_exp not in spectra:
        fallback = choose_reference_exposure_by_snr(spectra)
        print(f'[WARNING] Reference exposure not found; using highest-S/N exposure {fallback}')
        ref_exp = fallback

    raw_obj_name = get_object_name(spectra, ref_exp)
    label = target_label or raw_obj_name
    print(f'Filtered exposures for {label}: {", ".join(sorted(spectra))}')
    obj_name = label
    print(f'\nObject identified: {raw_obj_name}')
    print(f'Output basename: {obj_name}')

    if config.get('detector_trace_plots', True):
        import hires_trace_plots
        hires_trace_plots.generate(data, config, obj_name)

    mode = config['rv_mode']
    arm_refs = choose_arm_references(spectra, ref_exp, prefer_coverage=False)
    shifts = {}
    for ccd, arm_ref in arm_refs.items():
        measured = (measure_all_exposure_shifts(spectra, coverage, arm_ref, ccds=(ccd,))
                    if mode == 'pixel_ccf' else {})
        for exp in spectra:
            if ccd not in spectra[exp]:
                continue
            value = measured.get(exp, {}).get(ccd)
            if exp == arm_ref or mode != 'pixel_ccf':
                value = {'final_shift': 0., 'kept_shifts': [0.], 'rejected_shifts': []}
            if value is not None:
                shifts.setdefault(exp, {})[ccd] = value
    print(f'RV mode: {mode}; pixel references by CCD: {arm_refs}')

    print(f'\nRobust shifts relative to reference exposure: {ref_exp}\n')
    for exp in shifts:
        print(f'Exposure: {exp}')
        for ccd in shifts[exp]:
            result = shifts[exp][ccd]
            print(
                f'  {ccd}  '
                f'shift = {result["final_shift"]} px   '
                f'kept = {len(result["kept_shifts"])}   '
                f'rejected = {len(result["rejected_shifts"])}'
            )

    aligned = apply_exposure_shifts(spectra, shifts, ref_exp)

    print('\nRunning MAKEE QA...')
    for ccd in ccds:
        qa_ref = arm_refs.get(ccd)
        if qa_ref not in aligned or ccd not in aligned[qa_ref]:
            continue
        output_pdf = output_dir / f'{obj_name}qa_makee_{ccd}.pdf'
        qa_orders_across_exposures(
            aligned,
            coverage,
            ref_exp=qa_ref,
            output_pdf=output_pdf,
            ccd=ccd,
        )

    ra_deg, dec_deg = infer_target_coordinates(spectra, ref_exp)
    loa_match = lookup_loa_vrad(
        ra_deg,
        dec_deg,
        config.get('loa_catalog_path', ''),
        coord_tol_arcsec=float(config.get('loa_coord_tol_arcsec', 10.0)),
        search_box_deg=float(config.get('loa_search_box_deg', 0.02)),
    )

    if mode == 'rv_native_first':
        path = Path(__file__).with_name('hires_native_rv.py')
        spec = importlib.util.spec_from_file_location('hires_native_rv', path)
        native = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(native)
        rv_detail = native.measure(spectra, ref_exp, config, types.SimpleNamespace(**globals()))
    else:
        rv_detail = measure_individual_rv_candidates(aligned, ref_exp, config, loa_match=loa_match)
        rv_detail = select_individual_rvs(rv_detail, config)
    rv_detail = apply_nightly_mean_overrides(rv_detail, config.get('rv_nightly_mean_overrides', {}))
    if config.get('rv_adopt_loa_all_ccds', False):
        from hires_rv_overrides import adopt_loa
        rv_detail = adopt_loa(rv_detail, loa_match, config.get('rv_loa_override_reason', ''), config.get('loa_catalog_path', ''))
    rv_detail['mode'] = mode
    rv_detail['pixel_references'] = arm_refs
    rv_detail['pixel_shifts'] = shifts
    if config.get('rv_strategy_note'):
        rv_detail['strategy_note'] = config['rv_strategy_note']
    (output_dir / f'{obj_name}_rv_details.json').write_text(json.dumps(rv_detail, indent=2))
    report_txt = write_rv_strategy_report(rv_detail, output_dir, obj_name)
    rv_results = summarize_rv_results(rv_detail)

    print('\nPer-CCD median RV from individual exposures:')
    for ccd_key in ('ccd1', 'ccd2', 'ccd3'):
        if ccd_key in rv_results:
            print(f'  {ccd_key}: {rv_results[ccd_key]:.2f} km/s')
    if loa_match is not None:
        print(f"LOA VRAD match: {loa_match['vrad']:.2f} km/s at {loa_match['sep_arcsec']:.2f} arcsec")
        for ccd_key in ('ccd1', 'ccd2', 'ccd3'):
            if ccd_key in rv_results:
                delta = float(rv_results[ccd_key]) - float(loa_match['vrad'])
                print(f'  {ccd_key} - LOA = {delta:.2f} km/s')

    aligned_rest = apply_individual_rv_corrections_to_aligned(aligned, rv_detail)
    if not any(aligned_rest.values()):
        raise RuntimeError('No exposures have an accepted RV; inspect the RV report before coaddition.')
    if config.get('coadd_scale_to_reference', False):
        from hires_coadd_scaling import scale_to_reference
        aligned_rest, scaling = scale_to_reference(aligned_rest, ref_exp)
        (output_dir / 'coadd_scaling.json').write_text(json.dumps(scaling, indent=2))
    coverage_rest = build_order_coverage_table(aligned_rest)
    coadd_function = coadd_with_full_coverage if config['coadd_union_orders'] else coadd_aligned_spectra
    rejection_report = []
    coadd = coadd_function(
        aligned_rest,
        coverage_rest,
        ref_exp,
        ccds=tuple(ccds),
        edge_trim=EDGE_TRIM,
        min_valid_fraction=float(config.get('coadd_min_valid_fraction', COADD_MIN_VALID_FRACTION)),
        preserve_regions=config['coadd_preserve_regions'],
        preserve_min_pixels=config['coadd_preserve_min_pixels'],
        sigma_clip=config.get('coadd_sigma_clip', 2.0),
        rejection_mode=config.get('coadd_rejection_mode', 'legacy'),
        bad_order_fraction=config.get('coadd_bad_order_fraction', 0.2),
        rejection_report=rejection_report,
    )
    (output_dir / 'coadd_rejection.json').write_text(json.dumps(dict(
        mode=config.get('coadd_rejection_mode', 'legacy'), sigma_clip=config.get('coadd_sigma_clip'),
        clipping_enabled=config.get('coadd_sigma_clip') is not None, records=rejection_report), indent=2))

    print('\nCoadd summary:')
    for ccd in coadd:
        print(
            f'{ccd}: '
            f'flux shape = {coadd[ccd]["flux"].shape}, '
            f'err shape = {coadd[ccd]["err"].shape}'
        )

    merged_rest = merge_orders_in_coadd(coadd, ccds=tuple(ccds), edge_trim=EDGE_TRIM)

    print('\nMerged summary:')
    for ccd in merged_rest:
        print(
            f'{ccd}: '
            f'n_points = {len(merged_rest[ccd]["wave"])}, '
            f'wave range = {merged_rest[ccd]["wave"][0]:.2f} - {merged_rest[ccd]["wave"][-1]:.2f}'
        )

    plot_merged_ccds(
        merged_rest,
        output_dir / f'{obj_name}_merged_overview.png',
        smooth=5,
    )
    zero_rv = {ccd: 0.0 for ccd in coadd}
    diag.plot_feature_grid_rest_from_coadd(
        coadd,
        zero_rv,
        output_dir / f'{obj_name}_merged_features.png',
    )
    diag.generate_iron_window_products(
        coadd,
        zero_rv,
        output_dir / f'{obj_name}_fe_quality.png',
        output_dir / f'{obj_name}_fe_eqw.csv',
        obj_name,
    )
    save_coadd_to_fits(
        coadd,
        output_dir,
        prefix=f'{obj_name}coadd',
        rv_results=rv_results,
        loa_match=loa_match,
        rv_detail=rv_detail,
        rv_report_file=report_txt,
    )
    save_merged_to_fits(
        merged_rest,
        output_dir,
        prefix=f'{obj_name}merged_rest',
        rv_results=rv_results,
        loa_match=loa_match,
        rv_detail=rv_detail,
        rv_report_file=report_txt,
    )

    if arm_qa is not None and len(dates) == 1:
        arm_qa_root = base_path / dates[0] / 'makee'
        if arm_qa_root.exists():
            try:
                arm_qa.generate_object_arm_qa(
                    arm_qa_root,
                    output_dir,
                    config.get('dimm_cache_dir', ''),
                    rv_detail['exposure_order'],
                    object_prefix=obj_name,
                )
            except Exception as e:
                print(f'[WARNING] Arm S/N QA failed for {obj_name}: {e}')


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', required=True, type=Path, help='JSON handle configuration')
    parser.add_argument('--rv-mode', choices=['pixel_ccf','no_pixel_ccf','rv_native_first'])
    args = parser.parse_args()
    config = json.loads(args.config.read_text())
    if args.rv_mode:
        config['rv_mode'] = args.rv_mode
    main(config)
