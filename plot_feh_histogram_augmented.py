from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

CATALOG = Path('/home/aguado/Desktop/HIRES_keck_shared/hires_synple_catalog_seed.csv')
OUT = Path('/home/aguado/Desktop/HIRES_keck_shared/feh_histogram_augmented.png')


def main() -> None:
    df = pd.read_csv(CATALOG)
    feh = pd.to_numeric(df['ferre_feh'], errors='coerce').dropna().tolist()
    feh.extend([-6.0, -4.8, -4.8])
    feh = np.array(feh, dtype=float)

    fig, ax = plt.subplots(figsize=(4.79, 3.52), dpi=100)
    bins = np.linspace(-7.0, -3.0, 9)
    ax.hist(feh, bins=bins, color='#1f77b4', alpha=0.95)

    ax.set_xlim(-7.0, -3.0)
    ax.set_xlabel('[Fe/H]')
    ax.set_ylabel('Number of stars')

    fig.tight_layout()
    fig.savefig(OUT, bbox_inches='tight')
    plt.close(fig)


if __name__ == '__main__':
    main()
