"""Merge per-star digitized abundance CSVs (stars/*.csv) into one wide master table.

Each star contributes two columns per species: A(X)_LTE and A(X)_NLTE.
Upper limits are kept as the numeric A(X) value with a companion _uplim column
(True/False) rather than folded into the number, so downstream code decides
how to render the '<' sign.
"""
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent
STARS_DIR = ROOT / 'stars'

STAR_ORDER = [
    'ye_36160',
    'J0715-7334',
    'SDSSJ1029+1729_Caffau2024',
    'Scl_AS0039_Skuladottir2024',
    'JPLUS_Placco2021',
]


def load_star(name):
    df = pd.read_csv(STARS_DIR / f'{name}.csv')
    if df.empty:
        return None
    df = df.set_index('species')
    return df


def main():
    names = STAR_ORDER + sorted(f.stem for f in STARS_DIR.glob('*.csv') if f.stem not in STAR_ORDER)
    tables = {name: load_star(name) for name in names}
    tables = {k: v for k, v in tables.items() if v is not None}

    all_species = []
    seen = set()
    for df in tables.values():
        for sp in df.index:
            if sp not in seen:
                seen.add(sp)
                all_species.append(sp)

    z_lookup = {}
    for df in tables.values():
        for sp, row in df.iterrows():
            z_lookup.setdefault(sp, row['Z'])
    all_species.sort(key=lambda sp: z_lookup[sp])

    out = pd.DataFrame(index=all_species)
    out.index.name = 'species'
    out['Z'] = [z_lookup[sp] for sp in all_species]

    for name, df in tables.items():
        lte_col = f'{name}_A(X)_LTE'
        lte_ul_col = f'{name}_LTE_uplim'
        nlte_col = f'{name}_A(X)_NLTE'
        nlte_ul_col = f'{name}_NLTE_uplim'
        out[f'{name}_A(X)_solar'] = df['A_X_solar'].reindex(all_species)
        out[lte_col] = df['A_X_LTE'].reindex(all_species)
        out[lte_ul_col] = df['A_X_LTE_uplim'].reindex(all_species)
        out[nlte_col] = df['A_X_NLTE'].reindex(all_species)
        out[nlte_ul_col] = df['A_X_NLTE_uplim'].reindex(all_species)

    out_path = ROOT / 'master_abundance_table.csv'
    out.to_csv(out_path)
    print(f'Wrote {out_path} with {len(out)} species x {len(tables)} stars:', list(tables))


if __name__ == '__main__':
    main()
