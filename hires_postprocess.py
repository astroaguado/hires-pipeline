#!/usr/bin/env python3
from __future__ import annotations

import os
import json
import hashlib
from pathlib import Path

import numpy as np
from astropy.io import fits


# =========================
# USER INPUT
# =========================
DEFAULT_INPUT_DIR = Path("~/Desktop/desi/keck_2025A/output_hires").expanduser()
INPUT_DIR = Path(os.environ.get("HIRES_POSTPROCESS_INPUT_DIR", os.environ.get("HIRES_OUTPUT_DIR", str(DEFAULT_INPUT_DIR)))).expanduser()
OUTPUT_DIR = Path(os.environ.get("HIRES_POSTPROCESS_OUTPUT_DIR", str(INPUT_DIR))).expanduser()

OBJECT_PREFIX = os.environ.get("HIRES_POSTPROCESS_OBJECT_PREFIX", "AUTO")

# Trim applied BEFORE continuum estimation / normalization
EDGE_TRIM = int(os.environ.get("HIRES_POSTPROCESS_EDGE_TRIM", "100"))

# Continuum fit configuration
EDGE_TRIM_FIT = int(os.environ.get("HIRES_POSTPROCESS_EDGE_TRIM_FIT", "180"))
NBINS_CONT = int(os.environ.get("HIRES_POSTPROCESS_NBINS_CONT", "25"))
CONT_PERCENTILE = float(os.environ.get("HIRES_POSTPROCESS_CONT_PERCENTILE", "90.0"))
CONT_POLY_DEGREE = int(os.environ.get("HIRES_POSTPROCESS_CONT_POLY_DEGREE", "3"))

# Order rejection after normalization
MIN_SN_ORDER = float(os.environ.get("HIRES_POSTPROCESS_MIN_SN_ORDER", "2.0"))


# =========================
# I/O
# =========================
def load_coadd_ccd(filepath):
    with fits.open(filepath) as hdul:
        header = hdul[0].header.copy()
        wave = hdul["WAVE"].data
        flux = hdul["FLUX"].data
        err = hdul["ERR"].data
        flat = hdul["FLAT"].data
    return header, wave, flux, err, flat


# =========================
# PREPARATION
# =========================
def trim_orders(wave, flux, err, edge_trim=100, preserve_regions=((6550., 6580.),)):
    """
    Trim order edges BEFORE continuum estimation.
    """
    w = wave.copy()
    f = flux.copy()
    e = err.copy()

    if edge_trim > 0:
        w[:, :edge_trim] = np.nan
        w[:, -edge_trim:] = np.nan
        f[:, :edge_trim] = np.nan
        f[:, -edge_trim:] = np.nan
        e[:, :edge_trim] = np.nan
        e[:, -edge_trim:] = np.nan

    for lo, hi in preserve_regions:
        good = (wave >= lo) & (wave <= hi) & np.isfinite(flux) & np.isfinite(err) & (err > 0)
        w[good], f[good], e[good] = wave[good], flux[good], err[good]
    return w, f, e


# =========================
# CONTINUUM / NORMALIZATION
# =========================
def estimate_continuum_iterative(
    wave,
    flux,
    poly_degree=2,
    n_iter=5,
    lowrej=2.0,
    highrej=3.0,
    broad_size=201,
    broad_threshold_low=0.02,
    broad_threshold_high=0.02,
    broad_dilate=20,
    min_broad_width=15,
):
    from scipy.ndimage import median_filter, binary_dilation

    cont = np.full_like(flux, np.nan)

    for i in range(flux.shape[0]):
        w = wave[i]
        f = flux[i].copy()

        good = np.isfinite(w) & np.isfinite(f)
        if np.sum(good) < 50:
            continue

        x = w[good]
        y = f[good].copy()

        smooth = median_filter(y, size=broad_size)
        valid = (smooth > 0) & np.isfinite(smooth)
        resid = np.zeros_like(y)
        resid[valid] = (y[valid] - smooth[valid]) / smooth[valid]

        mask_low = resid < -broad_threshold_low
        mask_high = resid > broad_threshold_high
        mask_broad = keep_only_broad_features(mask_low | mask_high, min_width=min_broad_width)
        mask_broad = binary_dilation(mask_broad, iterations=broad_dilate)

        for _ in range(n_iter):
            if len(y) < poly_degree + 1:
                break

            fit_mask = ~mask_broad
            if np.sum(fit_mask) < poly_degree + 1:
                fit_mask = np.ones_like(y, dtype=bool)

            p = np.polyfit(x[fit_mask], y[fit_mask], poly_degree)
            yfit = np.polyval(p, x)
            resid_fit = y - yfit

            sigma = 1.4826 * np.nanmedian(np.abs(resid_fit))
            if not np.isfinite(sigma) or sigma == 0:
                break

            bad_low = resid_fit < -lowrej * sigma
            bad_high = resid_fit > highrej * sigma
            bad = bad_low | bad_high
            y[bad] = yfit[bad]

        fit_mask = ~mask_broad
        if np.sum(fit_mask) < poly_degree + 1:
            fit_mask = np.ones_like(y, dtype=bool)

        p = np.polyfit(x[fit_mask], y[fit_mask], poly_degree)
        cont_i = np.polyval(p, w)
        cont_i[~np.isfinite(cont_i)] = np.nan
        cont_i[cont_i <= 0] = np.nan
        cont[i] = cont_i

        if i == 0:
            print("Broad fraction (order 0):", np.mean(mask_broad))

    return cont


def normalize_with_continuum(flux, err, cont):
    norm_flux = np.full_like(flux, np.nan, dtype=float)
    norm_err = np.full_like(err, np.nan, dtype=float)

    good = np.isfinite(flux) & np.isfinite(err) & np.isfinite(cont) & (cont > 0)
    norm_flux[good] = flux[good] / cont[good]
    norm_err[good] = err[good] / cont[good]
    return norm_flux, norm_err


def keep_only_broad_features(mask, min_width=25):
    """
    Keep only contiguous masked regions wider than min_width pixels.
    """
    mask = np.asarray(mask, dtype=bool)
    out = np.zeros_like(mask, dtype=bool)

    n = len(mask)
    i = 0
    while i < n:
        if not mask[i]:
            i += 1
            continue

        j = i + 1
        while j < n and mask[j]:
            j += 1

        if (j - i) >= min_width:
            out[i:j] = True

        i = j

    return out


# =========================
# ORDER FILTERING
# =========================
def filter_orders_by_sn(flux, err, sn_threshold=2.0):
    keep = []
    for i in range(flux.shape[0]):
        f = flux[i]
        e = err[i]
        good = np.isfinite(f) & np.isfinite(e) & (e > 0)

        if np.sum(good) < 100:
            keep.append(False)
            continue

        sn = np.nanmedian(f[good] / e[good])
        keep.append(sn >= sn_threshold)

    return np.array(keep, dtype=bool)


# =========================
# MERGE ORDERS
# =========================
def merge_orders(wave, flux, err, edge_trim=0):
    all_wave = []
    all_flux = []
    all_ivar = []

    for i in range(flux.shape[0]):
        w = wave[i].copy()
        f = flux[i].copy()
        e = err[i].copy()

        if edge_trim > 0:
            w[:edge_trim] = np.nan
            w[-edge_trim:] = np.nan
            f[:edge_trim] = np.nan
            f[-edge_trim:] = np.nan
            e[:edge_trim] = np.nan
            e[-edge_trim:] = np.nan

        good = np.isfinite(w) & np.isfinite(f) & np.isfinite(e) & (e > 0)
        if np.sum(good) == 0:
            continue

        ivar = 1.0 / (e[good] ** 2)
        all_wave.append(w[good])
        all_flux.append(f[good])
        all_ivar.append(ivar)

    if len(all_wave) == 0:
        return np.array([]), np.array([]), np.array([])

    all_wave = np.concatenate(all_wave)
    all_flux = np.concatenate(all_flux)
    all_ivar = np.concatenate(all_ivar)

    idx = np.argsort(all_wave)
    all_wave = all_wave[idx]
    all_flux = all_flux[idx]
    all_ivar = all_ivar[idx]

    wave_key = np.round(all_wave, 6)

    uniq_wave = []
    uniq_flux = []
    uniq_err = []

    i = 0
    n = len(wave_key)
    while i < n:
        j = i + 1
        while j < n and wave_key[j] == wave_key[i]:
            j += 1

        w = all_wave[i:j]
        f = all_flux[i:j]
        iv = all_ivar[i:j]

        w_mean = np.average(w, weights=iv)
        f_mean = np.average(f, weights=iv)
        e_mean = np.sqrt(1.0 / np.sum(iv))

        uniq_wave.append(w_mean)
        uniq_flux.append(f_mean)
        uniq_err.append(e_mean)
        i = j

    return np.array(uniq_wave), np.array(uniq_flux), np.array(uniq_err)


# =========================
# QA
# =========================
def plot_orders_diagnostic_pdf(wave, flux, cont, norm_flux, outfile, title=""):
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages

    print(f"Generating diagnostic PDF: {outfile}")
    n_orders = flux.shape[0]

    with PdfPages(outfile) as pdf:
        for i in range(n_orders):
            w = wave[i]
            f = flux[i]
            c = cont[i]
            fn = norm_flux[i]

            good_flux = np.isfinite(w) & np.isfinite(f)
            good_cont = np.isfinite(w) & np.isfinite(c)
            good_norm = np.isfinite(w) & np.isfinite(fn)

            if np.sum(good_flux) < 50:
                continue

            fig, axes = plt.subplots(3, 1, figsize=(10, 7), sharex=True)
            axes[0].plot(w[good_flux], f[good_flux], lw=0.5)
            axes[0].set_ylabel("Flux")
            axes[0].set_title(f"{title} — Order {i}")

            axes[1].plot(w[good_flux], f[good_flux], lw=0.4, alpha=0.35)
            if np.sum(good_cont) > 0:
                axes[1].plot(w[good_cont], c[good_cont], lw=1.0)
            axes[1].set_ylabel("Continuum")

            if np.sum(good_norm) > 0:
                axes[2].plot(w[good_norm], fn[good_norm], lw=0.5)
            axes[2].axhline(1.0, ls="--", lw=0.5)
            axes[2].set_ylabel("Normalized")
            axes[2].set_xlabel("Wavelength")

            for ax in axes:
                ax.grid(alpha=0.15)

            plt.tight_layout()
            pdf.savefig()
            plt.close()

    print(f"Saved diagnostic PDF: {outfile}")


# =========================
# SAVE
# =========================
def save_1d_spectrum(wave, flux, err, outfile, header=None, experimental=None):
    col1 = fits.Column(name="WAVE", format="D", array=wave)
    col2 = fits.Column(name="FLUX", format="D", array=flux)
    col3 = fits.Column(name="ERR", format="D", array=err)

    hdu0 = fits.PrimaryHDU()
    if header is not None:
        for key, value in header.items():
            if key in {'SIMPLE', 'BITPIX', 'NAXIS', 'EXTEND'}:
                continue
            try:
                hdu0.header[key] = value
            except Exception:
                pass
    hdu0.header['PRODUCT'] = 'HIRES MAKEE final 1D spectrum'
    columns = [col1, col2, col3]
    if experimental is not None:
        columns.append(fits.Column(name="EXPERIMENTAL", format="B", array=experimental))
    hdu1 = fits.BinTableHDU.from_columns(columns)
    fits.HDUList([hdu0, hdu1]).writeto(outfile, overwrite=True)
    print(f"Saved: {outfile}")


# =========================
# MAIN
# =========================
def main(input_dir=None, output_dir=None, method=None):
    input_dir = Path(input_dir).expanduser() if input_dir is not None else INPUT_DIR
    output_dir = Path(output_dir).expanduser() if output_dir is not None else OUTPUT_DIR
    output_dir.mkdir(parents=True, exist_ok=True)

    method = method or os.environ.get('HIRES_POSTPROCESS_METHOD', 'frozen_overlap')
    if method == 'frozen_overlap':
        from hires_frozen_merge import process_directory
        return process_directory(input_dir, output_dir)
    if method == 'overlap':
        from hires_order_merge import process_directory
        return process_directory(input_dir, output_dir,
                                 resampler=os.environ.get('HIRES_POSTPROCESS_RESAMPLER', 'native_bins'))
    if method != 'legacy':
        raise ValueError('HIRES_POSTPROCESS_METHOD must be frozen_overlap, legacy or overlap')

    files = sorted(input_dir.glob("*coadd_ccd*.fits"))
    print(f"Found {len(files)} files")
    for f in files:
        print("  ", f)

    for file in files:
        print(f"\nProcessing: {file.name}")
        header0, wave, flux, err, flat = load_coadd_ccd(file)

        wave_trim, flux_trim, err_trim = trim_orders(
            wave,
            flux,
            err,
            edge_trim=EDGE_TRIM,
        )

        cont = estimate_continuum_iterative(
            wave_trim,
            flux_trim,
            poly_degree=CONT_POLY_DEGREE,
            n_iter=5,
            lowrej=1.0,
            highrej=2.0,
            broad_size=60,
            broad_threshold_high=1.02,
            broad_threshold_low=0.98,
            broad_dilate=100,
            min_broad_width=15,
        )

        flux_norm, err_norm = normalize_with_continuum(
            flux_trim,
            err_trim,
            cont,
        )

        pdf_file = output_dir / (file.stem + "_diagnostic.pdf")
        plot_orders_diagnostic_pdf(
            wave_trim,
            flux_trim,
            cont,
            flux_norm,
            pdf_file,
            title=file.name,
        )

        keep = filter_orders_by_sn(
            flux_norm,
            err_norm,
            sn_threshold=MIN_SN_ORDER,
        )

        # A strong, real Halpha segment must survive a weak remainder of its order.
        ha = (wave_trim >= 6550) & (wave_trim <= 6580) & np.isfinite(flux_norm) & np.isfinite(err_norm) & (err_norm > 0)
        for i in range(len(keep)):
            if ha[i].sum() >= 30 and np.median(flux_norm[i, ha[i]] / err_norm[i, ha[i]]) >= MIN_SN_ORDER:
                keep[i] = True

        wave_keep = wave_trim[keep]
        flux_keep = flux_norm[keep]
        err_keep = err_norm[keep]

        w1d, f1d, e1d = merge_orders(
            wave_keep,
            flux_keep,
            err_keep,
            edge_trim=0,
        )

        out_name = file.name
        if "_coadd_" in out_name:
            out_name = out_name.replace("_coadd_", "_final_")
        elif "coadd_" in out_name:
            out_name = out_name.replace("coadd_", "final_")
        else:
            out_name = f"{file.stem}_final.fits"
        outfile = output_dir / out_name
        experimental = np.zeros(len(w1d), dtype=np.uint8)
        with fits.open(file) as hd:
            if 'EXPERIMENTAL' in hd:
                masks = hd['EXPERIMENTAL'].data[keep]
                for wrow, frow, erow, mask in zip(wave_keep, flux_keep, err_keep, masks):
                    good = np.isfinite(wrow) & np.isfinite(frow) & np.isfinite(erow) & (erow > 0)
                    if good.any():
                        experimental |= (np.interp(w1d, wrow[good], mask[good], left=0, right=0) > 0).astype(np.uint8)
        if header0.get('EDGEXTR', False):
            header0['EDGEWAVE'] = 'EXTRAPOLATED'
        header0['HAPRESRV'] = True
        save_1d_spectrum(w1d, f1d, e1d, outfile, header=header0, experimental=experimental)
    (output_dir / 'postprocess_provenance.json').write_text(json.dumps(dict(source=str(Path(__file__).resolve()), sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(), edge_trim=EDGE_TRIM, min_sn_order=MIN_SN_ORDER, preserve_regions=[[6550,6580]]), indent=2))


if __name__ == "__main__":
    main()
