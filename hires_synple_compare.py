#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from matplotlib.ticker import FixedLocator, MaxNLocator, ScalarFormatter

import hires_diagnostic_plots as diag

DEFAULT_PRODUCTS_ROOT = Path('/home/aguado/Desktop/HIRES_keck_shared/synple_products')


class ModelSpec(tuple):
    __slots__ = ()

    @property
    def label(self):
        return self[0]

    @property
    def color(self):
        return self[1]

    @property
    def npz_path(self):
        return self[2]

    @property
    def wave(self):
        return self[3]

    @property
    def norm(self):
        return self[4]


def parse_model_arg(raw: str):
    parts = raw.split('|')
    if len(parts) != 3:
        raise argparse.ArgumentTypeError('Each --model must be LABEL|COLOR|NPZ_PATH')
    label, color, npz = [p.strip() for p in parts]
    npz_path = Path(npz).expanduser()
    if not npz_path.exists():
        raise argparse.ArgumentTypeError(f'Model NPZ not found: {npz_path}')
    data = np.load(npz_path)
    wave = np.asarray(data['wave'], dtype=float)
    norm = np.asarray(data['norm_r'], dtype=float)
    return ModelSpec((label, color, npz_path, wave, norm))


def object_products_dir(object_label: str, products_root: Path | None = None) -> Path:
    root = Path(products_root) if products_root is not None else DEFAULT_PRODUCTS_ROOT
    return root.expanduser() / str(object_label)


def ensure_products_layout(base_dir: Path):
    atmos = base_dir / 'atmospheres'
    models = base_dir / 'synple_models'
    logs = base_dir / 'synple_logs'
    plots = base_dir / 'plots'
    for d in (atmos, models, logs, plots):
        d.mkdir(parents=True, exist_ok=True)
    return atmos, models, logs, plots


def load_coadd_flexible(coadd_dir: Path, run_name: str):
    coadd = {}
    header0 = None
    for ccd in ('ccd1', 'ccd2', 'ccd3'):
        candidates = [
            coadd_dir / f'{run_name}coadd_{ccd}.fits',
            coadd_dir / f'{run_name}_coadd_{ccd}.fits',
        ]
        fp = next((p for p in candidates if p.exists()), None)
        if fp is None:
            continue
        with fits.open(fp) as hdul:
            if header0 is None:
                header0 = hdul[0].header.copy()
            coadd[ccd] = {
                'wave': np.array(hdul['WAVE'].data, dtype=float),
                'flux': np.array(hdul['FLUX'].data, dtype=float),
                'err': np.array(hdul['ERR'].data, dtype=float),
                'nexp': np.array(hdul['NEXP'].data, dtype=int),
            }
    if not coadd:
        raise FileNotFoundError(f'No coadd FITS found for run_name={run_name} in {coadd_dir}')
    return coadd, (header0 or fits.Header())


def normalize_observed_window_from_coadd(coadd, spec):
    wmin, wmax = spec['plot']
    norm_cfg = spec['norm']
    fit_window = spec.get('fit_window')
    exclude = spec.get('exclude')
    wave_slice, flux_slice, _, _ = diag._window_slice_from_coadd(coadd, {}, wmin, wmax)
    if wave_slice is None or len(wave_slice) < 8:
        return None
    if fit_window is not None:
        fit_cfg = dict(norm_cfg)
        fit_w0, fit_w1 = fit_window
        wave_fit, flux_fit, _, _ = diag._window_slice_from_coadd(coadd, {}, fit_w0, fit_w1)
        if wave_fit is None or len(wave_fit) < 16:
            flux_norm = diag.normalize_with_local_continuum(wave_slice, flux_slice, norm_cfg)
        else:
            if exclude:
                mask = np.ones_like(wave_fit, dtype=bool)
                for ex0, ex1 in exclude:
                    mask &= (wave_fit < ex0) | (wave_fit > ex1)
                fit_cfg['mask'] = mask
            flux_norm = diag.normalize_with_external_continuum(wave_slice, flux_slice, wave_fit, flux_fit, fit_cfg)
    else:
        flux_norm = diag.normalize_with_local_continuum(wave_slice, flux_slice, norm_cfg)
    return wave_slice, flux_norm


def slice_model(model_wave, model_norm, spec):
    wmin, wmax = spec['plot']
    m = np.isfinite(model_wave) & np.isfinite(model_norm) & (model_wave >= wmin) & (model_wave <= wmax)
    if np.count_nonzero(m) < 8:
        return None, None
    return model_wave[m], model_norm[m]


def plot_feature_compare(coadd_dir: Path, run_name: str, models: list[ModelSpec], out_png: Path):
    coadd, _ = load_coadd_flexible(coadd_dir, run_name)
    ncols = 5
    nrows = int(np.ceil(len(diag.FEATURE_WINDOWS) / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(18, 3.1 * nrows), sharey=False)
    axes = np.atleast_1d(axes).ravel()
    for ax, win in zip(axes, diag.FEATURE_WINDOWS):
        observed = normalize_observed_window_from_coadd(coadd, win)
        wmin, wmax = win['plot']
        plot_ylim = win.get('ylim', (0.75, 1.08))
        color = diag.wavelength_to_rgb(0.5 * (wmin + wmax))
        ax.axvspan(wmin, wmax, color=color, alpha=0.25, zorder=0)
        if observed is not None:
            ow, of = observed
            ax.plot(ow, of, color='black', lw=0.85, zorder=4)
            plot_ylim = diag.compute_window_ylim(of, plot_ylim)
        else:
            ax.text(0.5, 0.5, 'no data', transform=ax.transAxes, ha='center', va='center', fontsize=8, color='0.4')
        for model in models:
            sw, sf = slice_model(model.wave, model.norm, win)
            if sw is not None:
                ax.plot(sw, sf, color=model.color, lw=0.9, alpha=0.95, zorder=5)
                if observed is None:
                    plot_ylim = diag.compute_window_ylim(sf, plot_ylim)
        ax.set_xlim(wmin, wmax)
        ax.set_ylim(*plot_ylim)
        ax.set_title(win['label'], fontsize=10)
        ax.set_xlabel('Wavelength (A)', fontsize=8)
        ax.set_ylabel('Norm. flux', fontsize=8)
        ax.tick_params(axis='both', direction='in', top=True, right=True)
        ax.tick_params(axis='x', labelrotation=45, labelsize=7)
        ax.tick_params(axis='y', labelsize=7)
        ax.xaxis.set_major_locator(MaxNLocator(nbins=3, integer=True))
        xformatter = ScalarFormatter(useOffset=False)
        xformatter.set_scientific(False)
        ax.xaxis.set_major_formatter(xformatter)
        yticks = list(MaxNLocator(nbins=3).tick_values(*plot_ylim))
        if plot_ylim[0] <= 1.0 <= plot_ylim[1] and not any(abs(t - 1.0) < 1e-8 for t in yticks):
            yticks.append(1.0)
        yticks = sorted(t for t in yticks if plot_ylim[0] <= t <= plot_ylim[1])
        ax.yaxis.set_major_locator(FixedLocator(yticks))
        for xline, _label in win.get('lines', []):
            ax.axvline(xline, color='0.35', lw=0.7, ls='--', alpha=0.7, zorder=1.5)
    for ax in axes[len(diag.FEATURE_WINDOWS):]:
        ax.axis('off')
    fig.suptitle('Rest-frame diagnostic windows with synthetic overlays', fontsize=12, y=0.995)
    handles = [plt.Line2D([0], [0], color='black', lw=1.0, label='Observed')]
    handles.extend(plt.Line2D([0], [0], color=m.color, lw=1.0, label=m.label) for m in models)
    fig.legend(handles=handles, loc='upper right', frameon=False, bbox_to_anchor=(0.985, 0.992), fontsize=8)
    plt.tight_layout(rect=(0.0, 0.0, 1.0, 0.985))
    plt.savefig(out_png, dpi=180)
    plt.close(fig)


def plot_iron_compare(coadd_dir: Path, run_name: str, models: list[ModelSpec], out_png: Path):
    coadd, _ = load_coadd_flexible(coadd_dir, run_name)
    ncols = 3
    nrows = int(np.ceil(len(diag.IRON_WINDOWS) / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(12.8, 3.4 * nrows), sharey=False)
    axes = np.atleast_1d(axes).ravel()
    for ax, spec in zip(axes, diag.IRON_WINDOWS):
        w0, w1 = spec['plot']
        fit_w0, fit_w1 = spec['fit']
        center = spec['center']
        title = spec['label']
        halfwidth = float(spec.get('core_mask_halfwidth', 0.18))
        color = diag.wavelength_to_rgb(center)
        ax.axvspan(w0, w1, color=color, alpha=0.25, zorder=0)
        window = diag.extract_normalized_window_from_coadd(
            coadd, {}, w0, w1, diag.IRON_NORM_CFG,
            pad=0.25,
            fit_window=(fit_w0, fit_w1),
            fit_exclude=(center - halfwidth, center + halfwidth),
        )
        if window is None:
            ax.text(0.5, 0.5, 'no coverage', transform=ax.transAxes, ha='center', va='center', fontsize=8, color='0.4')
            ax.set_xlim(w0, w1)
            ax.set_ylim(0.10, 1.08)
            ax.set_title(title, fontsize=10)
            ax.set_xlabel('Wavelength (A)', fontsize=9)
            ax.tick_params(axis='both', direction='in', top=True, right=True, labelsize=8)
            ax.xaxis.set_major_formatter(ScalarFormatter(useOffset=False))
            ax.yaxis.set_major_formatter(ScalarFormatter(useOffset=False))
            ax.xaxis.set_major_locator(MaxNLocator(nbins=4))
            continue
        wave = window['wave']
        flux_norm = window['flux_norm']
        ax.plot(wave, flux_norm, color='black', lw=0.85, zorder=5)
        model_spec = {
            'plot': spec['plot'],
            'norm': dict(diag.IRON_NORM_CFG),
            'fit_window': (fit_w0, fit_w1),
            'exclude': [(center - halfwidth, center + halfwidth)],
        }
        for model in models:
            sw, sf = slice_model(model.wave, model.norm, model_spec)
            if sw is not None:
                ax.plot(sw, sf, color=model.color, lw=0.9, alpha=0.95, zorder=5.5)
        finite = flux_norm[np.isfinite(flux_norm)]
        ymin = np.nanpercentile(finite, 1) - 0.03 if finite.size else 0.10
        ymin = max(0.10, min(0.80, float(ymin)))
        ymax = max(1.03, float(np.nanpercentile(finite, 99) + 0.02)) if finite.size else 1.08
        ymax = min(1.10, ymax)
        ax.axvline(center, color='0.35', lw=0.7, ls='--', alpha=0.8, zorder=2)
        ax.set_xlim(w0, w1)
        ax.set_ylim(ymin, ymax)
        ax.set_title(title, fontsize=10)
        ax.set_xlabel('Wavelength (A)', fontsize=9)
        ax.tick_params(axis='both', direction='in', top=True, right=True, labelsize=8)
        ax.xaxis.set_major_formatter(ScalarFormatter(useOffset=False))
        ax.yaxis.set_major_formatter(ScalarFormatter(useOffset=False))
        ax.xaxis.set_major_locator(MaxNLocator(nbins=4))
    for ax in axes[len(diag.IRON_WINDOWS):]:
        ax.axis('off')
    axes[0].set_ylabel('Normalized flux', fontsize=9)
    handles = [plt.Line2D([0], [0], color='black', lw=1.0, label='Observed')]
    handles.extend(plt.Line2D([0], [0], color=m.color, lw=1.0, label=m.label) for m in models)
    fig.legend(handles=handles, loc='upper right', frameon=False, bbox_to_anchor=(0.985, 0.995), fontsize=8)
    fig.tight_layout(rect=(0.0, 0.0, 1.0, 0.97))
    plt.savefig(out_png, dpi=220)
    plt.close(fig)


def parse_args():
    p = argparse.ArgumentParser(description='Shared synple compare plots for merged_features and 9 Fe lines')
    p.add_argument('--object', default=None, help='Object label; used to infer synple_products/<object> and default run-name')
    p.add_argument('--coadd-dir', required=True, help='Directory containing observed coadd FITS from the HIRES handle')
    p.add_argument('--products-root', default=str(DEFAULT_PRODUCTS_ROOT), help='Root directory for shared synple products')
    p.add_argument('--products-dir', default=None, help='Explicit synple product directory for this object; overrides --products-root/--object')
    p.add_argument('--run-name', default=None, help='Run/object prefix used in coadd files; defaults to --object')
    p.add_argument('--model', action='append', required=True, type=parse_model_arg, help='LABEL|COLOR|NPZ_PATH. Repeat as needed.')
    p.add_argument('--features-out', default=None, help='Explicit output PNG for merged_features compare')
    p.add_argument('--iron-out', default=None, help='Explicit output PNG for 9-line iron compare')
    p.add_argument('--skip-features', action='store_true')
    p.add_argument('--skip-iron', action='store_true')
    return p.parse_args()


def main():
    args = parse_args()
    if args.products_dir is not None:
        base_dir = Path(args.products_dir).expanduser()
    else:
        if args.object is None:
            raise SystemExit('Either --products-dir or --object is required')
        base_dir = object_products_dir(args.object, Path(args.products_root).expanduser())
    _atmos, _models, _logs, plots_dir = ensure_products_layout(base_dir)
    run_name = args.run_name or args.object
    if run_name is None:
        raise SystemExit('--run-name is required when --object is not supplied')
    coadd_dir = Path(args.coadd_dir).expanduser()
    features_out = Path(args.features_out).expanduser() if args.features_out else (plots_dir / f'{run_name}_merged_features_synple_compare.png')
    iron_out = Path(args.iron_out).expanduser() if args.iron_out else (plots_dir / f'{run_name}_fe_quality_compare.png')
    if not args.skip_features:
        plot_feature_compare(coadd_dir, run_name, list(args.model), features_out)
        print(features_out)
    if not args.skip_iron:
        plot_iron_compare(coadd_dir, run_name, list(args.model), iron_out)
        print(iron_out)


if __name__ == '__main__':
    main()
