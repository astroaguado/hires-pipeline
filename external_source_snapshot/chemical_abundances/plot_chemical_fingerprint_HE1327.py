"""Twin of plot_chemical_fingerprint.py, with the CEMP-no star HE1327-2326
(Frebel et al. 2008, 1D LTE; A(X) values from our curated pigs/generate_two_XH.py
HE1327_1DLTE table) overplotted as a solid red upward triangle. HE1327-2326 is
carbon-rich, so the y-axis is extended up to [X/H]=-1 to fit its carbon point.

HE1327-2326 has no NLTE abundances in our digitized source, so in the NLTE
panel it is shown with its LTE values (same fallback rule as every other
star: NLTE where available, LTE otherwise).
"""
from pathlib import Path
import plot_chemical_fingerprint as base

PLOTS_DIR = base.PLOTS_DIR

HE1327 = dict(label='HE1327$-$2326 (Frebel+08)', file='HE1327-2326.csv', overrides={})


def main():
    patterns = {key: base.build_star_pattern(info) for key, info in base.STARS.items()}
    patterns['HE1327-2326'] = base.build_star_pattern(HE1327)

    extra = dict(key='HE1327-2326', label=HE1327['label'],
                 color='#D62728', marker='^', ms=9.6)

    base.plot_pattern(
        patterns, 'XH_LTE', 'LTE_uplim',
        'Chemical fingerprint (LTE), C to Ba — with HE1327$-$2326',
        PLOTS_DIR / 'chemical_fingerprint_LTE_with_HE1327.pdf',
        ylim_top=-1.0, extra=extra,
    )
    base.plot_pattern(
        patterns, 'XH_NLTE', 'NLTE_uplim',
        'Chemical fingerprint (NLTE where available), C to Ba — with HE1327$-$2326',
        PLOTS_DIR / 'chemical_fingerprint_NLTE_with_HE1327.pdf',
        ylim_top=-1.0, extra=extra,
    )


if __name__ == '__main__':
    main()
