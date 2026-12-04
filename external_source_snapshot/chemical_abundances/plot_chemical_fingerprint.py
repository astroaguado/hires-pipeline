"""Chemical-abundance fingerprint ([X/H] vs Z, C to Ba) for the 5 UMP/EMP stars.

Reads stars/*.csv (A(X) LTE/NLTE digitized from each source paper) and derives
[X/H] = A_X - A_X,sun directly from each star's own solar scale, so every star
stays internally consistent with its own paper.

Produces two PDFs:
  plots/chemical_fingerprint_LTE.pdf   - all stars, LTE values
  plots/chemical_fingerprint_NLTE.pdf  - NLTE where each star has an NLTE
                                          A(X) for that element, falling back
                                          to the LTE value otherwise (best
                                          available abundance, no gaps)

Upper limits keep the normal marker and get a solid downward arrow in the same
color growing out of the point. The line connects every available value
(detections and limits alike) to trace the full pattern; it only breaks where
a star has no measurement at all for that element.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
STARS_DIR = ROOT / 'stars'
PLOTS_DIR = ROOT.parent / 'plots'

plt.rcParams.update({'font.size': 12, 'axes.labelsize': 13, 'ps.fonttype': 42,
                      'pdf.fonttype': 42, 'axes.spines.top': True, 'axes.spines.right': True})

# Li, O and K dropped per feedback (Li: evolution/depletion, not nucleosynthetic
# signature here; O and K: not available for most of the sample).
ELEMENTS = [
    (6, 'C'), (11, 'Na'), (12, 'Mg'),
    (13, 'Al'), (14, 'Si'), (20, 'Ca'), (21, 'Sc'), (22, 'Ti'),
    (24, 'Cr'), (25, 'Mn'), (26, 'Fe'), (27, 'Co'), (28, 'Ni'),
    (38, 'Sr'), (56, 'Ba'),
]

DEFAULT_SPECIES = {
    6: 'CH', 11: 'NaI', 12: 'MgI', 13: 'AlI',
    14: 'SiI', 20: 'CaI', 21: 'ScII', 22: 'TiII',
    24: 'CrI', 25: 'MnI', 26: 'FeI', 27: 'CoI', 28: 'NiI',
    38: 'SrII', 56: 'BaII',
}

STARS = {
    'ye_36160': dict(label='Gaia DR3 6876732649422636160', file='ye_36160.csv', overrides={}),
    'J0715-7334': dict(label='J0715$-$7334 (Ji+26)', file='J0715-7334.csv', overrides={}),
    'SDSSJ1029+1729_Caffau2024': dict(label='SDSS J1029+1729 (Caffau+24)',
                                       file='SDSSJ1029+1729_Caffau2024.csv', overrides={}),
    'Scl_AS0039_Skuladottir2024': dict(label='AS0039, Scl (Skúladóttir+24)',
                                        file='Scl_AS0039_Skuladottir2024.csv',
                                        overrides={6: 'CH_corr'}),
    'JPLUS_Placco2021': dict(label='SPLUS J2104$-$0049 (Placco+21)',
                              file='JPLUS_Placco2021.csv', overrides={}),
}

COLORS = ['#0072B2', '#D55E00', '#009E73', '#8B6BB1', '#CC79A7']
MARKERS = ['o', 'D', '*', 's', 'p']
MARKER_SIZE_BOOST = {'*': 1.9, 'p': 1.25}

# Pale background bands marking broad nucleosynthetic production channels.
BANDS = [
    (5.0, 7.0, '#f4d9c6', 'light\nelements'),
    (10.0, 20.5, '#d7e8d4', 'odd-elements'),
    (20.5, 30.5, '#d8e3f2', 'iron peak'),
    (36.0, 58.0, '#ecdcf0', 'neutron capture'),
]


def get(row, col):
    if col not in row or pd.isna(row[col]):
        return np.nan
    return row[col]


def build_star_pattern(info):
    df = pd.read_csv(STARS_DIR / info['file']).set_index('species')

    zs, lte_vals, lte_ul, nlte_vals, nlte_ul = [], [], [], [], []
    for z, elname in ELEMENTS:
        sp = info['overrides'].get(z, DEFAULT_SPECIES.get(z))
        if sp not in df.index:
            zs.append(z); lte_vals.append(np.nan); lte_ul.append(False)
            nlte_vals.append(np.nan); nlte_ul.append(False)
            continue
        row = df.loc[sp]
        a_sun = get(row, 'A_X_solar')
        a_lte = get(row, 'A_X_LTE')
        a_nlte = get(row, 'A_X_NLTE')
        lte_u = bool(row.get('A_X_LTE_uplim', False)) and not pd.isna(row.get('A_X_LTE_uplim', False))
        nlte_u = bool(row.get('A_X_NLTE_uplim', False)) and not pd.isna(row.get('A_X_NLTE_uplim', False))

        zs.append(z)
        lte_val = a_lte - a_sun if not (np.isnan(a_lte) or np.isnan(a_sun)) else np.nan
        lte_vals.append(lte_val)
        lte_ul.append(lte_u)
        if not np.isnan(a_nlte) and not np.isnan(a_sun):
            # NLTE correction available for this element in this star
            nlte_vals.append(a_nlte - a_sun)
            nlte_ul.append(nlte_u)
        else:
            # no NLTE correction reported: fall back to the LTE value so the
            # "NLTE" panel stays a complete pattern (best available value)
            nlte_vals.append(lte_val)
            nlte_ul.append(lte_u)

    return pd.DataFrame({'Z': zs, 'XH_LTE': lte_vals, 'LTE_uplim': lte_ul,
                          'XH_NLTE': nlte_vals, 'NLTE_uplim': nlte_ul})


def plot_pattern(patterns, value_col, uplim_col, title, out_path, ylim_top=-3.0, extra=None, stars=None, ax=None, ylabel="[X/H]", legend=True):
    """extra: optional dict(key=..., info=..., color=..., marker=..., ms=...)
    for a comparison star drawn with its own fixed style on top of everyone."""
    registry = STARS if stars is None else stars
    standalone = ax is None
    if standalone:fig, ax = plt.subplots(figsize=(12, 6.5))
    else:fig=ax.figure

    for lo, hi, color, label in BANDS:
        if label=='neutron capture':hi=max(hi,max(z for z,_ in ELEMENTS)+2)
        ax.axvspan(lo, hi, color=color, alpha=0.55, zorder=0, lw=0)
        ax.text((lo + hi) / 2, 0.965, label, transform=ax.get_xaxis_transform(),
                ha='center', va='top', fontsize=9, color='.35', style='italic')

    # draw ye_36160 last (highest zorder) so its fingerprint stays on top of
    # every other star and is never hidden behind them
    on_top = 'ye_36160'
    draw_order = [k for k in registry if k != on_top] + ([on_top] if on_top in registry else [])
    top_boost = 10

    for key in draw_order:
        i = list(registry).index(key)
        info = registry[key]
        pat = patterns[key]
        color, marker = info.get('color', COLORS[i % len(COLORS)]), info.get('marker', MARKERS[i % len(MARKERS)])
        ms = 8 * MARKER_SIZE_BOOST.get(marker, 1.0)
        zbase = top_boost if key == on_top else 0
        z = pat['Z'].values
        v = pat[value_col].values
        ul = pat[uplim_col].values
        has_val = ~np.isnan(v)
        if not has_val.any():
            continue

        # NaNs break the line wherever an element has no measurement.
        zz,vv=(z[has_val],v[has_val]) if info.get('connect_missing',False) else (z,v)
        ax.plot(zz, vv, '-', color=color, lw=1.4, alpha=0.85, zorder=2 + zbase)

        solid = has_val & ~ul
        is_ul = has_val & ul
        ax.plot(z[has_val], v[has_val], marker, color=color, ms=ms, mec='k', mew=0.5,
                 zorder=3 + zbase, label=info['label'])

        for zz, vv in zip(z[is_ul], v[is_ul]):
            ax.annotate('', xy=(zz, vv - 0.35), xytext=(zz, vv - 0.03),
                        arrowprops=dict(arrowstyle='-|>', color=color,
                                        lw=2.0, mutation_scale=16),
                        zorder=4 + zbase)

    if extra is not None:
        pat = patterns[extra['key']]
        color, marker, ms = extra['color'], extra['marker'], extra.get('ms', 11)
        z = pat['Z'].values
        v = pat[value_col].values
        ul = pat[uplim_col].values
        has_val = ~np.isnan(v)
        if has_val.any():
            zbase = 0
            ax.plot(z, v, '-', color=color, lw=1.6, alpha=0.9, zorder=2 + zbase)
            ax.plot(z[has_val], v[has_val], marker, color=color, ms=ms, mec='k', mew=0.6,
                     zorder=3 + zbase, label=extra['label'])
            is_ul = has_val & ul
            for zz, vv in zip(z[is_ul], v[is_ul]):
                ax.annotate('', xy=(zz, vv - 0.35), xytext=(zz, vv - 0.03),
                            arrowprops=dict(arrowstyle='-|>', color=color,
                                            lw=2.0, mutation_scale=16),
                            zorder=4 + zbase)

    ax.axhline(0, color='.55', ls=':', lw=0.9, zorder=1)
    ax.set_xticks([z for z, _ in ELEMENTS])
    ax.set_xticklabels([])
    ax.tick_params(axis='x', length=0)

    # stagger element symbols (even Z higher, odd Z lower) so they don't
    # collide with each other or with the data markers above them
    for z, el in ELEMENTS:
        y = -0.02 if z % 2 == 0 else -0.075
        ax.text(z, y, el, transform=ax.get_xaxis_transform(), ha='center',
                 va='top', fontsize=11)

    ax.set_xlabel('Element', labelpad=28)
    ax.set_ylabel(ylabel)
    shown=list(registry)+([extra['key']] if extra is not None else [])
    finite=np.concatenate([patterns[k][value_col].to_numpy(dtype=float) for k in shown])
    bottom=float(np.nanmin(finite))-.55
    ax.set_ylim(bottom=bottom, top=ylim_top)
    ax.set_title(title)
    ax.set_xlim(min(z for z,_ in ELEMENTS)-2, max(z for z,_ in ELEMENTS)+2)
    if legend:ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.17), fontsize=9.5,
               ncol=3, framealpha=0.92)
    ax.grid(False)
    if standalone:
        fig.tight_layout()
        fig.savefig(out_path, bbox_inches='tight')
        plt.close(fig)
        print('Wrote', out_path)
    return ax


def main():
    patterns = {key: build_star_pattern(info) for key, info in STARS.items()}
    plot_pattern(patterns, 'XH_LTE', 'LTE_uplim',
                 'Chemical fingerprint (LTE), C to Ba',
                 PLOTS_DIR / 'chemical_fingerprint_LTE.pdf')
    plot_pattern(patterns, 'XH_NLTE', 'NLTE_uplim',
                 'Chemical fingerprint (NLTE where available), C to Ba',
                 PLOTS_DIR / 'chemical_fingerprint_NLTE.pdf')


if __name__ == '__main__':
    main()
