#!/usr/bin/env python3
from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
from astropy.io import fits

FEATURE_WINDOWS = [
    {'plot': (3613.0, 3614.6), 'label': 'Sc II 3613.83', 'norm': {'order': 1, 'niter': 7, 'lowrej': 1.3, 'highrej': 3.8}, 'ylim': (0.80, 1.08), 'lines': [(3613.829, 'Sc II')]},
    {'plot': (3709.5, 3711.0), 'label': 'Y II 3710.29', 'norm': {'order': 1, 'niter': 6, 'lowrej': 1.4, 'highrej': 4.0}, 'ylim': (0.80, 1.08), 'lines': [(3710.287, 'Y II')]},
    {'plot': (3758.5, 3760.0), 'label': 'Ti II 3759.29', 'norm': {'order': 1, 'niter': 7, 'lowrej': 1.3, 'highrej': 3.8}, 'ylim': (0.80, 1.08), 'lines': [(3759.291, 'Ti II')]},
    {'plot': (3773.6, 3775.0), 'label': 'Y II 3774.33', 'norm': {'order': 1, 'niter': 6, 'lowrej': 1.4, 'highrej': 4.0}, 'ylim': (0.80, 1.08), 'lines': [(3774.33, 'Y II')]},
    {'plot': (3836.0, 3837.5), 'label': 'Zr II 3836.76', 'norm': {'order': 1, 'niter': 6, 'lowrej': 1.4, 'highrej': 4.0}, 'ylim': (0.80, 1.08), 'lines': [(3836.76, 'Zr II')]},
    {'plot': (3870.0, 3890.0), 'label': 'CN 3870-3890', 'norm': {'order': 2, 'niter': 7, 'lowrej': 1.7, 'highrej': 3.5}, 'ylim': (0.65, 1.15), 'lines': []},
    {'plot': (3904.7, 3906.2), 'label': 'Si I 3905.52', 'norm': {'order': 1, 'niter': 7, 'lowrej': 1.2, 'highrej': 3.6}, 'ylim': (0.80, 1.08), 'lines': [(3905.523, 'Si I')]},
    {'plot': (3931.0, 3938.0), 'label': 'Ca II K + ISM + CH', 'norm': {'order': 1, 'niter': 7, 'lowrej': 1.7, 'highrej': 3.5}, 'ylim': (0.10, 1.15), 'fit_window': (3929.5, 3939.2), 'exclude': [(3932.85, 3936.25)], 'lines': [(3933.66, 'Ca II')]},
    {'plot': (3949.6, 3951.0), 'label': 'Y II 3950.35', 'norm': {'order': 1, 'niter': 6, 'lowrej': 1.4, 'highrej': 4.0}, 'ylim': (0.80, 1.08), 'lines': [(3950.35, 'Y II')]},
    {'plot': (3961.0, 3962.0), 'label': 'Al I 3961.52', 'norm': {'order': 1, 'niter': 10, 'lowrej': 0.0, 'highrej': 3.0}, 'ylim': (0.20, 1.15), 'lines': [(3961.52, 'Al I')]},
    {'plot': (3966.2, 3970.8), 'label': 'Ca II H 3968.47', 'norm': {'order': 1, 'niter': 7, 'lowrej': 1.7, 'highrej': 3.5}, 'ylim': (0.10, 1.15), 'fit_window': (3965.0, 3972.0), 'exclude': [(3967.6, 3969.3)], 'lines': [(3968.47, 'Ca II H')]},
    {'plot': (4029.8, 4031.5), 'label': 'Mn I 4030.75', 'norm': {'order': 1, 'niter': 7, 'lowrej': 1.3, 'highrej': 3.8}, 'ylim': (0.75, 1.08), 'lines': [(4030.753, 'Mn I')]},
    {'plot': (4044.0, 4047.0), 'label': 'Fe I 4045.81', 'norm': {'order': 1, 'niter': 6, 'lowrej': 1.6, 'highrej': 4.0}, 'ylim': (0.10, 1.15), 'lines': [(4045.81, 'Fe I')]},
    {'plot': (4072.7, 4074.2), 'label': 'Ce II 4073.47', 'norm': {'order': 1, 'niter': 6, 'lowrej': 1.4, 'highrej': 4.0}, 'ylim': (0.80, 1.08), 'lines': [(4073.47, 'Ce II')]},
    {'plot': (4076.5, 4079.0), 'label': 'Sr II 4077.71', 'norm': {'order': 1, 'niter': 6, 'lowrej': 1.5, 'highrej': 3.5}, 'ylim': (0.60, 1.15), 'lines': [(4077.71, 'Sr II')]},
    {'plot': (4085.9, 4087.5), 'label': 'La II 4086.71', 'norm': {'order': 1, 'niter': 6, 'lowrej': 1.4, 'highrej': 4.0}, 'ylim': (0.80, 1.08), 'lines': [(4086.71, 'La II')]},
    {'plot': (4120.0, 4121.6), 'label': 'Ce II 4120.83', 'norm': {'order': 1, 'niter': 6, 'lowrej': 1.2, 'highrej': 3.6}, 'ylim': (0.80, 1.08), 'lines': [(4120.83, 'Ce II')]},
    {'plot': (4122.4, 4124.0), 'label': 'La II 4123.22', 'norm': {'order': 1, 'niter': 6, 'lowrej': 1.2, 'highrej': 3.6}, 'ylim': (0.80, 1.08), 'lines': [(4123.22, 'La II')]},
    {'plot': (4128.8, 4130.5), 'label': 'Eu II 4129.70', 'norm': {'order': 1, 'niter': 6, 'lowrej': 1.2, 'highrej': 3.6}, 'ylim': (0.80, 1.08), 'lines': [(4129.70, 'Eu II')]},
    {'plot': (4120.4, 4122.2), 'label': 'Co I 4121.31', 'norm': {'order': 1, 'niter': 6, 'lowrej': 1.4, 'highrej': 4.0}, 'ylim': (0.80, 1.08), 'lines': [(4121.31, 'Co I')]},
    {'plot': (4204.2, 4205.8), 'label': 'Eu II 4205.05', 'norm': {'order': 1, 'niter': 7, 'lowrej': 1.4, 'highrej': 3.8}, 'ylim': (0.80, 1.08), 'lines': [(4205.05, 'Eu II')]},
    {'plot': (4208.2, 4209.8), 'label': 'Zr II 4208.98', 'norm': {'order': 1, 'niter': 7, 'lowrej': 1.4, 'highrej': 3.8}, 'ylim': (0.80, 1.08), 'lines': [(4208.98, 'Zr II')]},
    {'plot': (4225.7, 4227.7), 'label': 'Ca I 4226.73', 'norm': {'order': 1, 'niter': 7, 'lowrej': 1.5, 'highrej': 3.5}, 'ylim': (0.75, 1.10), 'lines': [(4226.73, 'Ca I')]},
    {'plot': (4226.5, 4241.5), 'label': 'CH 4226-4241', 'norm': {'order': 2, 'niter': 7, 'lowrej': 1.7, 'highrej': 3.5}, 'ylim': (0.65, 1.15), 'lines': []},
    {'plot': (4245.6, 4247.9), 'label': 'Sc II 4246.82', 'norm': {'order': 1, 'niter': 7, 'lowrej': 1.3, 'highrej': 3.8}, 'ylim': (0.80, 1.08), 'lines': [(4246.82, 'Sc II')]},
    {'plot': (4253.4, 4255.2), 'label': 'Cr I 4254.34', 'norm': {'order': 1, 'niter': 7, 'lowrej': 1.3, 'highrej': 3.8}, 'ylim': (0.80, 1.08), 'lines': [(4254.336, 'Cr I')]},
    {'plot': (4300.0, 4340.0), 'label': 'CH 4300-4340', 'norm': {'order': 2, 'niter': 7, 'lowrej': 1.7, 'highrej': 3.5}, 'ylim': (0.65, 1.15), 'lines': []},
    {'plot': (4374.1, 4375.7), 'label': 'Y II 4374.93', 'norm': {'order': 1, 'niter': 6, 'lowrej': 1.4, 'highrej': 4.0}, 'ylim': (0.80, 1.08), 'lines': [(4374.933, 'Y II')]},
    {'plot': (4809.7, 4811.3), 'label': 'Zn I 4810.53', 'norm': {'order': 1, 'niter': 8, 'lowrej': 1.0, 'highrej': 1.0, 'exclude': [(4810.33, 4810.73)]}, 'ylim': (0.80, 1.08), 'lines': [(4810.53, 'Zn I')]},
    {'plot': (4932.5, 4935.5), 'label': 'Ba II 4934.10', 'norm': {'order': 1, 'niter': 5, 'lowrej': 1.5, 'highrej': 4.0}, 'ylim': (0.80, 1.05), 'lines': [(4934.1, 'Ba II')]},
    {'plot': (4532.1, 4534.3), 'label': 'Ti I 4533.24', 'norm': {'order': 1, 'niter': 6, 'lowrej': 1.4, 'highrej': 4.0}, 'ylim': (0.80, 1.08), 'lines': [(4533.24, 'Ti I')]},
    {'plot': (4552.8, 4555.9), 'label': 'Ba II 4554.03', 'norm': {'order': 1, 'niter': 6, 'lowrej': 1.4, 'highrej': 4.0}, 'ylim': (0.75, 1.08), 'lines': [(4554.03, 'Ba II')]},
    {'plot': (5160.0, 5190.0), 'label': 'Mg I Triplet', 'norm': {'order': 2, 'niter': 7, 'lowrej': 1.7, 'highrej': 3.8}, 'ylim': (0.40, 1.15), 'lines': [(5167.3, 'Mg I'), (5172.7, 'Mg I'), (5183.6, 'Mg I')]},
    {'plot': (5168.1, 5170.1), 'label': 'Fe II 5169.02', 'norm': {'order': 1, 'niter': 6, 'lowrej': 1.6, 'highrej': 4.0}, 'ylim': (0.75, 1.10), 'lines': [(5169.02, 'Fe II')]},
    {'plot': (5215.3, 5217.3), 'label': 'Fe I 5216.27', 'norm': {'order': 1, 'niter': 6, 'lowrej': 1.6, 'highrej': 4.0}, 'ylim': (0.75, 1.10), 'lines': [(5216.27, 'Fe I')]},
    {'plot': (5231.9, 5234.1), 'label': 'Fe I 5232.94', 'norm': {'order': 1, 'niter': 6, 'lowrej': 1.6, 'highrej': 4.0}, 'ylim': (0.75, 1.10), 'lines': [(5232.94, 'Fe I')]},
    {'plot': (5476.0, 5477.8), 'label': 'Ni I 5476.90', 'norm': {'order': 1, 'niter': 6, 'lowrej': 1.4, 'highrej': 4.0}, 'ylim': (0.80, 1.08), 'lines': [(5476.90, 'Ni I')]},
    {'plot': (5886.0, 5902.0), 'label': 'Na I', 'norm': {'order': 2, 'niter': 7, 'lowrej': 1.7, 'highrej': 3.8}, 'ylim': (0.40, 1.15), 'lines': [(5889.95, 'Na I'), (5895.92, 'Na I')]},
    {'plot': (6251.7, 6253.5), 'label': 'Fe I 6252.56', 'norm': {'order': 1, 'niter': 6, 'lowrej': 1.6, 'highrej': 4.0}, 'ylim': (0.75, 1.10), 'lines': [(6252.56, 'Fe I')]},
    {'plot': (6494.1, 6495.9), 'label': 'Fe I 6494.98', 'norm': {'order': 1, 'niter': 6, 'lowrej': 1.6, 'highrej': 4.0}, 'ylim': (0.75, 1.10), 'lines': [(6494.98, 'Fe I')]},
    {'plot': (6706.2, 6709.3), 'label': 'Li I 6707.8', 'norm': {'order': 1, 'niter': 6, 'lowrej': 1.6, 'highrej': 4.0}, 'ylim': (0.70, 1.10), 'lines': [(6707.8, 'Li I')]},
    {'plot': (7770.0, 7777.0), 'label': 'O I Triplet', 'norm': {'order': 1, 'niter': 5, 'lowrej': 1.5, 'highrej': 4.0}, 'ylim': (0.85, 1.05), 'lines': [(7771.9, 'O I'), (7774.2, 'O I'), (7775.4, 'O I')]},
]

IRON_WINDOWS = [
    {
        'plot': (3718.5, 3721.5),
        'fit': (3718.35, 3721.55),
        'center': 3719.94,
        'label': 'Fe I 3719.94',
        'core_mask_halfwidth': 0.18,
    },
    {
        'plot': (3818.9, 3821.9),
        'fit': (3818.75, 3821.95),
        'center': 3820.43,
        'label': 'Fe I 3820.43',
        'core_mask_halfwidth': 0.18,
    },
    {
        'plot': (3858.4, 3861.4),
        'fit': (3858.25, 3861.45),
        'center': 3859.91,
        'label': 'Fe I 3859.91',
        'core_mask_halfwidth': 0.18,
    },
    {
        'plot': (4044.3, 4047.3),
        'fit': (4044.15, 4047.45),
        'center': 4045.81,
        'label': 'Fe I 4045.81',
        'core_mask_halfwidth': 0.20,
    },
    {
        'plot': (5168.1, 5170.1),
        'fit': (5167.95, 5170.15),
        'center': 5169.02,
        'label': 'Fe II 5169.02',
        'core_mask_halfwidth': 0.18,
    },
    {
        'plot': (5215.3, 5217.3),
        'fit': (5215.15, 5217.45),
        'center': 5216.27,
        'label': 'Fe I 5216.27',
        'core_mask_halfwidth': 0.18,
    },
    {
        'plot': (5231.9, 5234.1),
        'fit': (5231.75, 5234.25),
        'center': 5232.94,
        'label': 'Fe I 5232.94',
        'core_mask_halfwidth': 0.18,
    },
    {
        'plot': (6251.7, 6253.5),
        'fit': (6251.55, 6253.65),
        'center': 6252.56,
        'label': 'Fe I 6252.56',
        'core_mask_halfwidth': 0.18,
    },
    {
        'plot': (6494.1, 6495.9),
        'fit': (6493.95, 6496.05),
        'center': 6494.98,
        'label': 'Fe I 6494.98',
        'core_mask_halfwidth': 0.18,
    },
]
IRON_NORM_CFG = {'order': 2, 'niter': 7, 'lowrej': 1.4, 'highrej': 3.2}
IRON_RESOLVING_POWER = 35000.0
IRON_EQW_FIELDS = [
    'run_name', 'line_label', 'center_angstrom', 'window_start', 'window_end',
    'eqw_ma', 'fit_mu', 'fit_sigma_angstrom', 'fit_depth', 'status', 'n_pixels'
]


def wavelength_to_rgb(wavelength_angstrom):
    wl = float(np.clip(wavelength_angstrom / 10.0, 380.0, 920.0))
    if wl < 440:
        red, green, blue = -(wl - 440) / 60.0, 0.0, 1.0
    elif wl < 490:
        red, green, blue = 0.0, (wl - 440) / 50.0, 1.0
    elif wl < 510:
        red, green, blue = 0.0, 1.0, -(wl - 510) / 20.0
    elif wl < 580:
        red, green, blue = (wl - 510) / 70.0, 1.0, 0.0
    elif wl < 645:
        red, green, blue = 1.0, -(wl - 645) / 65.0, 0.0
    elif wl < 705:
        red, green, blue = 1.0, 0.0, 0.0
    elif wl < 800:
        red, green, blue = 0.7, 0.5, 0.8
    elif wl < 880:
        red, green, blue = 0.5, 0.2, 0.6
    else:
        red, green, blue = 0.5, 0.5, 0.5
    return tuple(float(np.clip(value, 0.0, 1.0)) for value in (red, green, blue))


def pale_rgba(color_rgb, alpha=0.28):
    return color_rgb + (alpha,)


def fit_continuum_iterative(wave, flux, order=1, niter=6, lowrej=1.5, highrej=3.0, mask=None):
    good = np.isfinite(wave) & np.isfinite(flux)
    if mask is not None:
        good &= mask
    if good.sum() <= order + 1:
        coeffs = np.polyfit(wave[np.isfinite(wave) & np.isfinite(flux)], flux[np.isfinite(wave) & np.isfinite(flux)], min(order, 1))
        return np.polyval(coeffs, wave), coeffs
    work_mask = good.copy()
    for _ in range(max(int(niter), 1)):
        xfit = wave[work_mask]
        yfit = flux[work_mask]
        poly_order = min(int(order), len(xfit) - 1)
        coeffs = np.polyfit(xfit, yfit, poly_order)
        continuum = np.polyval(coeffs, wave)
        residuals = flux[work_mask] - continuum[work_mask]
        sigma = 1.4826 * np.median(np.abs(residuals - np.median(residuals)))
        if not np.isfinite(sigma) or sigma <= 0:
            sigma = np.std(residuals)
        if not np.isfinite(sigma) or sigma <= 0:
            break
        new_mask = good & (flux >= continuum - lowrej * sigma) & (flux <= continuum + highrej * sigma)
        if new_mask.sum() <= poly_order + 1 or np.array_equal(new_mask, work_mask):
            work_mask = new_mask if new_mask.sum() > poly_order + 1 else work_mask
            break
        work_mask = new_mask
    xfit = wave[work_mask]
    yfit = flux[work_mask]
    poly_order = min(int(order), len(xfit) - 1)
    coeffs = np.polyfit(xfit, yfit, poly_order)
    return np.polyval(coeffs, wave), coeffs


def normalize_with_local_continuum(wave, flux, config):
    mask = config.get("mask")
    exclude = config.get("exclude")
    if exclude:
        local_mask = np.ones_like(wave, dtype=bool)
        for w0, w1 in exclude:
            local_mask &= ~((wave >= w0) & (wave <= w1))
        mask = local_mask if mask is None else (mask & local_mask)
    continuum, _ = fit_continuum_iterative(
        wave, flux,
        order=config.get("order", 1),
        niter=config.get("niter", 6),
        lowrej=config.get("lowrej", 1.5),
        highrej=config.get("highrej", 3.0),
        mask=mask,
    )
    scale = np.nanmedian(np.abs(continuum[np.isfinite(continuum)]))
    tiny = max(scale * 1e-12, np.finfo(float).tiny)
    safe = np.where(np.abs(continuum) > tiny, continuum, np.nan)
    return flux / safe


def normalize_with_external_continuum(wave_plot, flux_plot, wave_fit, flux_fit, config):
    order = min(int(config.get("order", 1)), max(1, len(wave_fit) - 1))
    fit_mask = np.isfinite(wave_fit) & np.isfinite(flux_fit)
    if config.get("mask") is not None:
        fit_mask &= config.get("mask")
    if np.count_nonzero(fit_mask) <= order:
        return normalize_with_local_continuum(wave_plot, flux_plot, config)
    coeffs = np.polyfit(wave_fit[fit_mask], flux_fit[fit_mask], order)
    continuum_plot = np.polyval(coeffs, wave_plot)
    scale = np.nanmedian(np.abs(continuum_plot[np.isfinite(continuum_plot)]))
    tiny = max(scale * 1e-12, np.finfo(float).tiny)
    safe = np.where(np.abs(continuum_plot) > tiny, continuum_plot, np.nan)
    return flux_plot / safe


def load_coadd_from_output(output_dir: Path, run_name: str):
    coadd = {}
    header0 = None
    for ccd in ("ccd1", "ccd2", "ccd3"):
        fp = Path(output_dir) / f"{run_name}_coadd_{ccd}.fits"
        if not fp.exists():
            continue
        with fits.open(fp) as hdul:
            if header0 is None:
                header0 = hdul[0].header.copy()
            coadd[ccd] = {
                "wave": np.array(hdul["WAVE"].data, dtype=float),
                "flux": np.array(hdul["FLUX"].data, dtype=float),
                "err": np.array(hdul["ERR"].data, dtype=float),
                "nexp": np.array(hdul["NEXP"].data, dtype=int),
            }
    return coadd, (header0 or fits.Header())


def _rv_for_ccd(rv_results, ccd):
    return float(rv_results.get(ccd, 0.0))


def _window_slice_from_coadd(coadd, rv_results, wmin, wmax):
    segments = []
    dws = []
    for ccd in ("ccd1", "ccd2", "ccd3"):
        if ccd not in coadd:
            continue
        wave2d = np.array(coadd[ccd]["wave"], dtype=float)
        flux2d = np.array(coadd[ccd]["flux"], dtype=float)
        err2d = np.array(coadd[ccd]["err"], dtype=float)
        for iord in range(wave2d.shape[0]):
            wave_rest = wave2d[iord]
            flux = flux2d[iord]
            err = err2d[iord]
            mask = np.isfinite(wave_rest) & np.isfinite(flux) & np.isfinite(err) & (err > 0) & (wave_rest >= wmin) & (wave_rest <= wmax)
            if np.count_nonzero(mask) < 4:
                continue
            ws = wave_rest[mask]
            fs = flux[mask]
            es = err[mask]
            o = np.argsort(ws)
            ws, fs, es = ws[o], fs[o], es[o]
            d = np.diff(ws)
            d = d[np.isfinite(d) & (d > 0)]
            if d.size:
                dws.append(np.median(d))
            segments.append((ws, fs, es))
    if not segments:
        return None, None, None, None
    step = float(np.median(dws)) if dws else (wmax - wmin) / 200.0
    step = max(step, 1e-4)
    grid = np.arange(wmin, wmax + 0.5 * step, step)
    sumw = np.zeros_like(grid)
    sumwf = np.zeros_like(grid)
    nseg = np.zeros_like(grid, dtype=int)
    for ws, fs, es in segments:
        left, right = ws[0], ws[-1]
        use = (grid >= left) & (grid <= right)
        if np.count_nonzero(use) < 2:
            continue
        fg = np.interp(grid[use], ws, fs)
        eg = np.interp(grid[use], ws, es)
        iv = np.zeros_like(fg)
        good = np.isfinite(eg) & (eg > 0)
        iv[good] = 1.0 / (eg[good] ** 2)
        sumw[use] += iv
        sumwf[use] += iv * fg
        nseg[use] += (iv > 0).astype(int)
    good = sumw > 0
    if np.count_nonzero(good) < 8:
        return None, None, None, None
    wave = grid[good]
    flux = sumwf[good] / sumw[good]
    err = np.sqrt(1.0 / sumw[good])
    nseg = nseg[good]
    return wave, flux, err, nseg


def extract_normalized_window_from_coadd(
    coadd,
    rv_results,
    w0,
    w1,
    norm_cfg,
    pad=0.6,
    fit_window=None,
    fit_exclude=None,
):
    wave_full, flux_full, err_full, nseg_full = _window_slice_from_coadd(coadd, rv_results, w0 - pad, w1 + pad)
    if wave_full is None or len(wave_full) < 8:
        return None
    try:
        if fit_window is not None:
            fit_w0, fit_w1 = fit_window
            wave_fit, flux_fit, _, _ = _window_slice_from_coadd(coadd, rv_results, fit_w0, fit_w1)
            if wave_fit is not None and len(wave_fit) >= 12:
                fit_cfg = dict(norm_cfg)
                if fit_exclude is not None:
                    ex0, ex1 = fit_exclude
                    fit_cfg['mask'] = (wave_fit < ex0) | (wave_fit > ex1)
                flux_norm_full = normalize_with_external_continuum(wave_full, flux_full, wave_fit, flux_fit, fit_cfg)
            else:
                flux_norm_full = normalize_with_local_continuum(wave_full, flux_full, norm_cfg)
        else:
            flux_norm_full = normalize_with_local_continuum(wave_full, flux_full, norm_cfg)
    except Exception:
        flux_norm_full = normalize_with_local_continuum(wave_full, flux_full, norm_cfg)
    mask = (wave_full >= w0) & (wave_full <= w1)
    if np.count_nonzero(mask) < 8:
        return None
    return {
        'wave': wave_full[mask],
        'flux_norm': flux_norm_full[mask],
        'err': err_full[mask] if err_full is not None else None,
        'nseg': nseg_full[mask] if nseg_full is not None else None,
    }



def compute_window_ylim(flux_norm, fallback_ylim, min_span=0.12):
    finite = np.asarray(flux_norm)[np.isfinite(flux_norm)]
    if finite.size < 8:
        return fallback_ylim
    p2 = float(np.nanpercentile(finite, 2))
    p98 = float(np.nanpercentile(finite, 98))
    span = max(p98 - p2, min_span)
    ymin = min(float(fallback_ylim[0]), p2 - 0.18 * span)
    ymax = max(float(fallback_ylim[1]), p98 + 0.18 * span)
    if not np.isfinite(ymin) or not np.isfinite(ymax) or ymax <= ymin:
        return fallback_ylim
    return (ymin, ymax)


def fit_gaussian_equivalent_width(wave, flux_norm, center=4045.81, resolving_power=IRON_RESOLVING_POWER):
    from scipy.optimize import curve_fit
    mask = np.isfinite(wave) & np.isfinite(flux_norm) & (wave >= center - 0.7) & (wave <= center + 0.7)
    if mask.sum() < 8:
        return None
    x = wave[mask]
    y = flux_norm[mask]
    sigma = float(center / (2.354820045 * resolving_power))
    def model(xx, depth, mu):
        return 1.0 - depth * np.exp(-0.5 * ((xx - mu) / sigma) ** 2)
    depth0 = float(np.clip(1.0 - np.nanmin(y), 0.01, 0.8))
    p0 = (depth0, center)
    bounds = ([0.0, center - 0.25], [1.2, center + 0.25])
    try:
        popt, _ = curve_fit(model, x, y, p0=p0, bounds=bounds, maxfev=20000)
    except Exception:
        return None
    depth, mu = map(float, popt)
    eqw_ma = 1000.0 * np.sqrt(2.0 * np.pi) * depth * sigma
    yfit = model(x, depth, mu)
    return {
        'wave': x,
        'fit': yfit,
        'eqw_ma': eqw_ma,
        'mu': mu,
        'sigma': sigma,
        'depth': depth,
        'resolving_power': float(resolving_power),
    }


def plot_feature_grid_rest_from_coadd(coadd, rv_results, output_path):
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FixedLocator, MaxNLocator, ScalarFormatter
    ncols = 5
    nrows = int(np.ceil(len(FEATURE_WINDOWS) / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(18, 3.1 * nrows), sharey=False)
    axes = np.atleast_1d(axes).ravel()
    for ax, spec in zip(axes, FEATURE_WINDOWS):
        wmin, wmax = spec['plot']
        label = spec['label']
        ylim = spec.get('ylim', (0.75, 1.08))
        norm_cfg = spec['norm']
        wave_slice, flux_slice, _, _ = _window_slice_from_coadd(coadd, rv_results, wmin, wmax)
        if wave_slice is None or len(wave_slice) < 8:
            ax.set_visible(False)
            continue
        try:
            fit_window = spec.get('fit_window')
            exclude = spec.get('exclude')
            if fit_window is not None:
                fit_cfg = dict(norm_cfg)
                wave_fit, flux_fit, _, _ = _window_slice_from_coadd(coadd, rv_results, fit_window[0], fit_window[1])
                if wave_fit is None or len(wave_fit) < 16:
                    flux_norm = normalize_with_local_continuum(wave_slice, flux_slice, norm_cfg)
                else:
                    if exclude:
                        mask = np.ones_like(wave_fit, dtype=bool)
                        for ex0, ex1 in exclude:
                            mask &= (wave_fit < ex0) | (wave_fit > ex1)
                        fit_cfg['mask'] = mask
                    flux_norm = normalize_with_external_continuum(wave_slice, flux_slice, wave_fit, flux_fit, fit_cfg)
            else:
                flux_norm = normalize_with_local_continuum(wave_slice, flux_slice, norm_cfg)
        except Exception:
            ax.set_visible(False)
            continue
        plot_ylim = compute_window_ylim(flux_norm, ylim)
        color = wavelength_to_rgb(0.5 * (wmin + wmax))
        ax.axvspan(wmin, wmax, color=color, alpha=0.25, zorder=0)
        ax.plot(wave_slice, flux_norm, color='black', lw=0.85, zorder=2)
        ax.set_xlim(wmin, wmax)
        ax.set_ylim(*plot_ylim)
        ax.set_title(label, fontsize=10)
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
        for xline, _label in spec.get('lines', []):
            ax.axvline(xline, color='0.35', lw=0.7, ls='--', alpha=0.7, zorder=1.5)
    for ax in axes[len(FEATURE_WINDOWS):]:
        ax.axis('off')
    fig.suptitle('Rest-frame diagnostic windows', fontsize=12, y=0.995)
    plt.tight_layout(rect=(0.0, 0.0, 1.0, 0.985))
    plt.savefig(output_path, dpi=170)
    plt.close(fig)


def generate_iron_window_products(coadd, rv_results, output_png, output_csv, run_name):
    import matplotlib.pyplot as plt
    from matplotlib.ticker import ScalarFormatter, MaxNLocator
    rows = []
    ncols = 3
    nrows = int(np.ceil(len(IRON_WINDOWS) / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(12.8, 3.4 * nrows), sharey=False)
    axes = np.atleast_1d(axes).ravel()
    for ax, spec in zip(axes, IRON_WINDOWS):
        w0, w1 = spec['plot']
        fit_w0, fit_w1 = spec['fit']
        center = spec['center']
        title = spec['label']
        halfwidth = float(spec.get('core_mask_halfwidth', 0.18))
        window = extract_normalized_window_from_coadd(
            coadd,
            rv_results,
            w0,
            w1,
            IRON_NORM_CFG,
            pad=0.25,
            fit_window=(fit_w0, fit_w1),
            fit_exclude=(center - halfwidth, center + halfwidth),
        )
        row = {
            'run_name': run_name, 'line_label': title, 'center_angstrom': f'{center:.2f}',
            'window_start': f'{w0:.2f}', 'window_end': f'{w1:.2f}', 'eqw_ma': '',
            'fit_mu': '', 'fit_sigma_angstrom': '', 'fit_depth': '', 'status': 'no_coverage', 'n_pixels': '0',
        }
        color = wavelength_to_rgb(center)
        ax.axvspan(w0, w1, color=color, alpha=0.25, zorder=0)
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
            rows.append(row)
            continue
        wave = window['wave']
        flux_norm = window['flux_norm']
        row['n_pixels'] = str(len(wave))
        ax.plot(wave, flux_norm, color='black', lw=0.85, zorder=5)
        fit = fit_gaussian_equivalent_width(wave, flux_norm, center=center)
        if fit is not None:
            ax.plot(fit['wave'], fit['fit'], color='crimson', lw=1.0, zorder=6)
            ax.text(0.04, 0.08, f"EQW = {fit['eqw_ma']:.1f} mA", transform=ax.transAxes, fontsize=8, color='crimson', ha='left', va='bottom')
            row['eqw_ma'] = f"{fit['eqw_ma']:.3f}"
            row['fit_mu'] = f"{fit['mu']:.5f}"
            row['fit_sigma_angstrom'] = f"{fit['sigma']:.5f}"
            row['fit_depth'] = f"{fit['depth']:.5f}"
            row['status'] = 'ok'
        else:
            row['status'] = 'fit_failed'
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
        rows.append(row)
    for ax in axes[len(IRON_WINDOWS):]:
        ax.axis('off')
    axes[0].set_ylabel('Normalized flux', fontsize=9)
    fig.tight_layout()
    plt.savefig(output_png, dpi=220)
    plt.close(fig)
    with open(output_csv, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=IRON_EQW_FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    return rows
