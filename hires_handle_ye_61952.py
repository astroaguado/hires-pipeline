#!/usr/bin/env python3
from __future__ import annotations

import importlib.util
from pathlib import Path

BASE_MODULE = Path('/home/aguado/Desktop/HIRES_keck_shared/hires_handle_base.py')
spec = importlib.util.spec_from_file_location('hires_handle_base', BASE_MODULE)
base = importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)

OUTPUT_DIR = Path('~/Desktop/desi/keck_2026A/output_hires_ye_61952').expanduser()

CONFIG = {
    'base_path': '/home/aguado/Desktop/desi/keck_2026A/HIRES_sci_98093_1/KOA_98093/HIRES/extracted',
    'dates': [''],
    'ccds': ['ccd1', 'ccd2', 'ccd3'],
    'target_label': 'ye_61952',
    'reference_exposure': 'HI.20260311.40612.50',
    'allowed_base_exposures': {
        'HI.20260311.40612.50',
    },
    'output_dir': str(OUTPUT_DIR),
    'rv_template_preset': 'desi_1917',
    'rv_template_dir': '',
}


def main() -> None:
    base.main(CONFIG)


if __name__ == '__main__':
    main()
