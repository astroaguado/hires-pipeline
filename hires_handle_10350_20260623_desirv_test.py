#!/usr/bin/env python3
from __future__ import annotations

import importlib.util
import math
from pathlib import Path

BASE_MODULE = Path('/home/aguado/Desktop/HIRES_keck_shared/hires_handle_base.py')
POST_MODULE = Path('/home/aguado/Desktop/HIRES_keck_shared/hires_postprocess.py')

base_spec = importlib.util.spec_from_file_location('hires_handle_base', BASE_MODULE)
base = importlib.util.module_from_spec(base_spec)
assert base_spec.loader is not None
base_spec.loader.exec_module(base)

post_spec = importlib.util.spec_from_file_location('hires_postprocess', POST_MODULE)
post = importlib.util.module_from_spec(post_spec)
assert post_spec.loader is not None
post_spec.loader.exec_module(post)

OUTPUT_DIR = Path('/home/aguado/Desktop/desi/keck_2026A_bis2/output_hires_10350_20260623_desirv_test')
CONFIG = {
    'base_path': '/home/aguado/Desktop/desi/keck_2026A_bis2/HIRES_sci_10350_20260623/KOA_29451/HIRES/extracted',
    'dates': [''],
    'ccds': ['ccd1', 'ccd2', 'ccd3'],
    'target_label': '10350_20260623',
    'reference_exposure': '',
    'allowed_base_exposures': {
        'HI.20260623.21287.94',
        'HI.20260623.23723.71',
        'HI.20260623.25560.65',
    },
    'output_dir': str(OUTPUT_DIR),
    'rv_template_preset': 'desi_1917',
    'rv_secondary_template_preset': 'sausage',
}

_ORIG_SELECT = base.select_individual_rvs

def _force_loa_select(rv_detail, config):
    rv_detail = _ORIG_SELECT(rv_detail, config)
    loa_vrad = rv_detail.get('loa_vrad')
    if loa_vrad is None:
        return rv_detail
    try:
        loa_vrad = float(loa_vrad)
    except Exception:
        return rv_detail
    if not math.isfinite(loa_vrad):
        return rv_detail

    exposure_order = list(rv_detail.get('exposure_order', []))
    exposures = rv_detail.get('exposures', {})
    for exp_name, exp_map in exposures.items():
        ccd1_anchor = loa_vrad
        for ccd in ('ccd1', 'ccd2', 'ccd3'):
            info = exp_map.get(ccd)
            if info is None:
                continue
            info['chosen_rv'] = loa_vrad
            info['chosen_source'] = 'loa'
            info['decision'] = 'force_loa_vrad'
            info['loa_vrad'] = loa_vrad
            if ccd != 'ccd1':
                info['anchor_rv'] = ccd1_anchor
                info['anchor_source'] = 'loa'

    rv_detail['global_ccd1_median'] = loa_vrad
    rv_detail['rv_donor_exposure'] = None
    rv_detail['rv_donor_value'] = loa_vrad
    rv_detail['good_rv_exposures'] = exposure_order
    rv_detail['bad_rv_exposures'] = []
    return rv_detail

base.select_individual_rvs = _force_loa_select


def main() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    base.main(CONFIG)
    post.main(input_dir=OUTPUT_DIR, output_dir=OUTPUT_DIR)


if __name__ == '__main__':
    main()
