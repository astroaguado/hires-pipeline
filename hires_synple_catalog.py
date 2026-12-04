from __future__ import annotations

import csv
import math
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable


def _clean(s: str | None) -> str:
    return (s or '').strip()


def _parse_float(s: str | None):
    s = _clean(s)
    if not s:
        return None
    s = s.replace(',', '.')
    try:
        return float(s)
    except ValueError:
        return None


def _split_aliases(raw: str | None) -> list[str]:
    text = _clean(raw)
    if not text:
        return []
    return [p.strip() for p in text.split(';') if p.strip()]


def _digit_keys(value: str | None) -> set[str]:
    digits = re.sub(r'\D', '', _clean(value))
    keys: set[str] = set()
    if digits:
        keys.add(digits)
        for n in (5, 6, 8):
            if len(digits) >= n:
                keys.add(digits[-n:])
    return keys


def _angular_sep_arcsec(ra0: float, dec0: float, ra1: float, dec1: float) -> float:
    dra = (ra1 - ra0) * math.cos(math.radians(dec0))
    ddec = dec1 - dec0
    return 3600.0 * math.hypot(dra, ddec)


@dataclass
class SynpleCatalogRow:
    desi_id: str
    source: str
    osiris_id: str
    ra_deg: float | None
    dec_deg: float | None
    mag: float | None
    desi_feh: float | None
    desi_cfe: float | None
    desi_teff: float | None
    desi_logg: float | None
    desi_ac: float | None
    ferre_feh: float | None
    ferre_cfe: float | None
    ferre_teff: float | None
    ferre_logg: float | None
    ferre_snr: float | None
    ferre_ac: float | None
    catalog_name: str | None = None
    match_method: str | None = None
    match_sep_arcsec: float | None = None

    @property
    def object_keys(self) -> list[str]:
        keys = {_clean(self.desi_id), _clean(self.osiris_id)}
        keys.update(_digit_keys(self.desi_id))
        return sorted(k for k in keys if k)


def load_catalog_rows(path: str | Path) -> list[SynpleCatalogRow]:
    rows: list[SynpleCatalogRow] = []
    with Path(path).open(newline='', encoding='utf-8') as f:
        for raw in csv.DictReader(f):
            rows.append(
                SynpleCatalogRow(
                    desi_id=_clean(raw.get('desi_id')),
                    source=_clean(raw.get('source')),
                    osiris_id=_clean(raw.get('osiris_id')),
                    ra_deg=_parse_float(raw.get('ra_deg')),
                    dec_deg=_parse_float(raw.get('dec_deg')),
                    mag=_parse_float(raw.get('mag')),
                    desi_feh=_parse_float(raw.get('desi_feh')),
                    desi_cfe=_parse_float(raw.get('desi_cfe')),
                    desi_teff=_parse_float(raw.get('desi_teff')),
                    desi_logg=_parse_float(raw.get('desi_logg')),
                    desi_ac=_parse_float(raw.get('desi_ac')),
                    ferre_feh=_parse_float(raw.get('ferre_feh')),
                    ferre_cfe=_parse_float(raw.get('ferre_cfe')),
                    ferre_teff=_parse_float(raw.get('ferre_teff')),
                    ferre_logg=_parse_float(raw.get('ferre_logg')),
                    ferre_snr=_parse_float(raw.get('ferre_snr')),
                    ferre_ac=_parse_float(raw.get('ferre_ac')),
                    catalog_name='seed',
                    match_method='label',
                )
            )
    return rows


def _golden_row_to_synple(raw: dict[str, str]) -> SynpleCatalogRow:
    return SynpleCatalogRow(
        desi_id=_clean(raw.get('name')),
        source='golden',
        osiris_id='',
        ra_deg=_parse_float(raw.get('RA')) if _parse_float(raw.get('RA')) is not None else _parse_float(raw.get('raJ2000')),
        dec_deg=_parse_float(raw.get('Dec')) if _parse_float(raw.get('Dec')) is not None else _parse_float(raw.get('decJ2000')),
        mag=_parse_float(raw.get('phot_g_mean_mag')) if _parse_float(raw.get('phot_g_mean_mag')) is not None else _parse_float(raw.get('G_0')),
        desi_feh=None,
        desi_cfe=None,
        desi_teff=None,
        desi_logg=None,
        desi_ac=None,
        ferre_feh=_parse_float(raw.get('FeH')),
        ferre_cfe=None,
        ferre_teff=_parse_float(raw.get('Teff')),
        ferre_logg=_parse_float(raw.get('logg')),
        ferre_snr=None,
        ferre_ac=None,
        catalog_name='golden_marked',
        match_method='coords',
    )


def _silver_row_to_synple(raw: dict[str, str]) -> SynpleCatalogRow:
    teff = _parse_float(raw.get('Teff_Ye'))
    logg = _parse_float(raw.get('logg_Ye'))
    feh = _parse_float(raw.get('FeH_Ye'))
    if teff is None:
        teff = _parse_float(raw.get('Teff_huang'))
    if logg is None:
        logg = _parse_float(raw.get('logg_huang'))
    if feh is None:
        feh = _parse_float(raw.get('FeH_huang'))
    return SynpleCatalogRow(
        desi_id=_clean(raw.get('name')),
        source='silver',
        osiris_id='',
        ra_deg=_parse_float(raw.get('RA')) if _parse_float(raw.get('RA')) is not None else _parse_float(raw.get('raJ2000')),
        dec_deg=_parse_float(raw.get('Dec')) if _parse_float(raw.get('Dec')) is not None else _parse_float(raw.get('decJ2000')),
        mag=_parse_float(raw.get('phot_g_mean_mag')) if _parse_float(raw.get('phot_g_mean_mag')) is not None else _parse_float(raw.get('G')),
        desi_feh=None,
        desi_cfe=None,
        desi_teff=None,
        desi_logg=None,
        desi_ac=None,
        ferre_feh=feh,
        ferre_cfe=None,
        ferre_teff=teff,
        ferre_logg=logg,
        ferre_snr=None,
        ferre_ac=None,
        catalog_name='silver_marked',
        match_method='coords',
    )


def load_fallback_catalog_rows(paths: Iterable[str | Path]) -> list[SynpleCatalogRow]:
    rows: list[SynpleCatalogRow] = []
    for path in paths:
        p = Path(path).expanduser()
        if not p.exists():
            continue
        parser = _golden_row_to_synple if 'golden' in p.name.lower() else _silver_row_to_synple
        with p.open(newline='', encoding='utf-8') as f:
            for raw in csv.DictReader(f):
                rows.append(parser(raw))
    return rows


def load_object_coordinates(path: str | Path) -> dict[str, tuple[float, float]]:
    coords: dict[str, tuple[float, float]] = {}
    with Path(path).open(newline='', encoding='utf-8') as f:
        for raw in csv.DictReader(f):
            ra = _parse_float(raw.get('ra_deg_mean'))
            dec = _parse_float(raw.get('dec_deg_mean'))
            if ra is None or dec is None:
                continue
            keys = {
                _clean(raw.get('group_id')),
                _clean(raw.get('object_field')),
                _clean(raw.get('targname_field')),
                _clean(raw.get('preferred_name')),
            }
            for alias in _split_aliases(raw.get('object_aliases')) + _split_aliases(raw.get('targname_aliases')):
                keys.add(alias)
            more = set()
            for key in list(keys):
                more.update(_digit_keys(key))
            keys.update(more)
            for key in keys:
                if key:
                    coords[key] = (ra, dec)
    return coords


def resolve_object_coordinates(object_label: str, inventory_path: str | Path) -> tuple[float, float] | None:
    coords = load_object_coordinates(inventory_path)
    label = _clean(object_label)
    if label in coords:
        return coords[label]
    label_digits = re.sub(r'\D', '', label)
    if label_digits:
        for key, value in coords.items():
            key_digits = re.sub(r'\D', '', key)
            if key_digits.endswith(label_digits):
                return value
    return None


def _resolve_by_label(object_label: str, rows: Iterable[SynpleCatalogRow]) -> SynpleCatalogRow:
    label = _clean(object_label)
    label_digits = re.sub(r'\D', '', label)

    exact: list[SynpleCatalogRow] = []
    suffix: list[SynpleCatalogRow] = []
    for row in rows:
        keys = row.object_keys
        if label in keys:
            exact.append(row)
            continue
        if label_digits:
            row_digits = re.sub(r'\D', '', row.desi_id)
            if row_digits.endswith(label_digits):
                suffix.append(row)

    if len(exact) == 1:
        return exact[0]
    if len(exact) > 1:
        raise ValueError(f'Ambiguous exact catalog match for {object_label}: {[r.desi_id for r in exact]}')
    if len(suffix) == 1:
        return suffix[0]
    if len(suffix) > 1:
        raise ValueError(f'Ambiguous suffix catalog match for {object_label}: {[r.desi_id for r in suffix]}')
    raise KeyError(f'No catalog match for {object_label}')


def _catalog_priority(row: SynpleCatalogRow) -> int:
    order = {'seed': 0, 'golden_marked': 1, 'silver_marked': 2}
    return order.get(row.catalog_name or '', 99)


def _resolve_by_coords(object_label: str, object_coords: tuple[float, float], rows: Iterable[SynpleCatalogRow], match_radius_arcsec: float) -> SynpleCatalogRow:
    ra0, dec0 = object_coords
    candidates: list[tuple[float, int, SynpleCatalogRow]] = []
    for row in rows:
        if row.ra_deg is None or row.dec_deg is None:
            continue
        sep = _angular_sep_arcsec(ra0, dec0, row.ra_deg, row.dec_deg)
        if sep <= match_radius_arcsec:
            candidates.append((sep, _catalog_priority(row), row))
    if not candidates:
        raise KeyError(f'No coordinate match for {object_label} within {match_radius_arcsec:.2f} arcsec')
    candidates.sort(key=lambda item: (item[0], item[1], _clean(item[2].desi_id)))
    best_sep, best_prio, best = candidates[0]
    if len(candidates) > 1:
        sep2, prio2, row2 = candidates[1]
        if abs(sep2 - best_sep) < 1e-6 and prio2 == best_prio:
            raise ValueError(f'Ambiguous coordinate match for {object_label}: {[r.desi_id for _, _, r in candidates[:5]]}')
    return SynpleCatalogRow(**{**best.__dict__, 'match_sep_arcsec': best_sep, 'match_method': 'coords'})


def _resolve_seed_by_short_suffix(object_label: str, rows: Iterable[SynpleCatalogRow]) -> SynpleCatalogRow:
    label_digits = re.sub(r'\D', '', _clean(object_label))
    if not label_digits:
        raise KeyError(f'No numeric suffix available for {object_label}')

    seed_rows = [row for row in rows if (row.catalog_name or '') == 'seed']
    trials = [
        ('seed_suffix5', False, 5),
        ('seed_suffix5_drop1', True, 5),
        ('seed_suffix4', False, 4),
        ('seed_suffix4_drop1', True, 4),
    ]
    ambiguities: list[str] = []

    for method, drop_last, n in trials:
        if len(label_digits) < n:
            continue
        target = label_digits[-n:]
        matches: list[SynpleCatalogRow] = []
        for row in seed_rows:
            row_digits = re.sub(r'\D', '', _clean(row.desi_id))
            if drop_last and row_digits:
                row_digits = row_digits[:-1]
            if row_digits.endswith(target):
                matches.append(row)
        if len(matches) == 1:
            return SynpleCatalogRow(**{**matches[0].__dict__, 'match_method': method, 'match_sep_arcsec': None})
        if len(matches) > 1:
            ambiguities.append(f'{method}: {[r.desi_id for r in matches[:8]]}')

    if ambiguities:
        raise ValueError(f'Ambiguous seed suffix match for {object_label}: {ambiguities[0]}')
    raise KeyError(f'No seed suffix match for {object_label}')


def resolve_row(object_label: str, rows: Iterable[SynpleCatalogRow], fallback_rows: Iterable[SynpleCatalogRow] | None = None, object_coords: tuple[float, float] | None = None, match_radius_arcsec: float = 1.0) -> SynpleCatalogRow:
    rows = list(rows)
    fallback_rows = list(fallback_rows) if fallback_rows is not None else []
    label = _clean(object_label).lower()
    prefer_fallback = label.startswith('ye')

    if object_coords is None:
        raise KeyError(f'No inventory coordinates for {object_label}')

    if prefer_fallback:
        if not fallback_rows:
            raise KeyError(f'No fallback catalogs loaded for {object_label}')
        return _resolve_by_coords(object_label, object_coords, fallback_rows, match_radius_arcsec)

    if object_coords is not None:
        try:
            return _resolve_by_coords(object_label, object_coords, [row for row in rows if (row.catalog_name or '') == 'seed'], match_radius_arcsec)
        except KeyError:
            pass

    try:
        return _resolve_seed_by_short_suffix(object_label, rows)
    except KeyError:
        pass

    if not fallback_rows:
        raise KeyError(f'No fallback catalogs loaded for {object_label}')
    return _resolve_by_coords(object_label, object_coords, fallback_rows, match_radius_arcsec)
