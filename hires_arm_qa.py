from __future__ import annotations

import csv
from datetime import datetime, timedelta
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.request import urlopen

import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits

CCD_LABELS = {'ccd1': 'blue', 'ccd2': 'green', 'ccd3': 'red'}
CCD_SUFFIX = {'ccd1': '_1', 'ccd2': '_2', 'ccd3': '_3'}
DEFAULT_DIMM_CACHE = Path('/home/aguado/Desktop/HIRES_keck_shared/mkwc_dimm_cache')
MKWC_DIMM_URL = 'http://mkwc.ifa.hawaii.edu/current/seeing/dimm/{night_id}.dimm.dat'


def fetch_dimm_series(cache_dir: Path, night_id: str):
    cache_dir.mkdir(parents=True, exist_ok=True)
    path = cache_dir / f'{night_id}.dimm.dat'
    url = MKWC_DIMM_URL.format(night_id=night_id)
    try:
        with urlopen(url, timeout=30) as resp:
            payload = resp.read()
    except (HTTPError, URLError, TimeoutError, ValueError):
        return None
    if not payload:
        return None
    path.write_bytes(payload)
    return path


def build_colors(night_order):
    cmap = plt.get_cmap('tab10')
    return {night: cmap(i % 10) for i, night in enumerate(night_order)}


def parse_wv_centers(flux_path: Path):
    h = fits.getheader(flux_path)
    nx = int(h['NAXIS1'])
    x = 0.5 * (nx - 1)
    centers = []
    for i in range(1, 200):
        key = f'WV_0_{i:02d}'
        if key not in h:
            break
        coeffs = [float(v) for v in str(h[key]).split()]
        lam = sum(c * (x ** p) for p, c in enumerate(coeffs))
        centers.append(lam)
    return np.array(centers, dtype=float)


def build_common_grid(all_centers, tol=5.0):
    vals = np.sort(np.array(all_centers, dtype=float))
    vals = vals[np.isfinite(vals)]
    if len(vals) == 0:
        return np.array([], dtype=float)
    clusters = []
    current = [vals[0]]
    for v in vals[1:]:
        if abs(v - np.mean(current)) <= tol:
            current.append(v)
        else:
            clusters.append(np.mean(current))
            current = [v]
    clusters.append(np.mean(current))
    return np.array(clusters, dtype=float)


def parse_utc_to_hst(date_obs, utc_str):
    dt_utc = datetime.strptime(f'{date_obs} {utc_str}', '%Y-%m-%d %H:%M:%S.%f')
    dt_hst = dt_utc - timedelta(hours=10)
    if dt_hst.hour >= 12:
        night_id = (dt_hst.date() + timedelta(days=1)).strftime('%Y%m%d')
    else:
        night_id = dt_hst.date().strftime('%Y%m%d')
    return dt_utc, dt_hst, night_id


def load_dimm_series(cache_dir: Path, night_id: str):
    path = cache_dir / f'{night_id}.dimm.dat'
    if not path.exists():
        path = fetch_dimm_series(cache_dir, night_id)
        if path is None:
            return None
    times = []
    see = []
    with path.open() as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) != 7:
                continue
            yyyy, mm, dd, hh, mi, ss, val = parts
            dt = datetime(int(yyyy), int(mm), int(dd), int(hh), int(mi), int(ss))
            times.append(dt)
            see.append(float(val))
    if not times:
        return None
    return np.array(times, dtype=object), np.array(see, dtype=float)


def nearest_dimm_value(dt_hst, night_id, dimm_cache):
    payload = dimm_cache.get(night_id)
    if payload is None:
        return np.nan, np.nan, None
    times, see = payload
    deltas = np.array([abs((t - dt_hst).total_seconds()) for t in times], dtype=float)
    j = int(np.argmin(deltas))
    return float(see[j]), float(deltas[j]), times[j]


def add_colored_date_labels(ax, night_order, colors, xs, ys):
    xs = np.asarray(xs, dtype=float)
    ys = np.asarray(ys, dtype=float)
    good = np.isfinite(xs) & np.isfinite(ys)
    if not np.any(good):
        tx, ty, ha, va = 0.01, 0.98, 'left', 'top'
    else:
        xs = xs[good]
        ys = ys[good]
        xmin, xmax = ax.get_xlim()
        ymin, ymax = ax.get_ylim()
        xnorm = (xs - xmin) / (xmax - xmin) if xmax > xmin else np.zeros(len(xs))
        ynorm = (ys - ymin) / (ymax - ymin) if ymax > ymin else np.zeros(len(ys))
        boxes = {
            'tl': ((0.00, 0.28), (0.72, 1.00), 0.01, 0.98, 'left', 'top'),
            'tr': ((0.72, 1.00), (0.72, 1.00), 0.99, 0.98, 'right', 'top'),
            'bl': ((0.00, 0.28), (0.00, 0.28), 0.01, 0.02, 'left', 'bottom'),
            'br': ((0.72, 1.00), (0.00, 0.28), 0.99, 0.02, 'right', 'bottom'),
        }
        best = None
        best_count = None
        for _, ((x0, x1), (y0, y1), tx0, ty0, ha0, va0) in boxes.items():
            count = int(np.sum((xnorm >= x0) & (xnorm <= x1) & (ynorm >= y0) & (ynorm <= y1)))
            if best_count is None or count < best_count:
                best = (tx0, ty0, ha0, va0)
                best_count = count
        tx, ty, ha, va = best
    step = 0.09 if va == 'top' else -0.09
    for i, night in enumerate(night_order):
        ax.text(tx, ty - i * step, night, color=colors.get(night, 'k'), transform=ax.transAxes,
                ha=ha, va=va, fontsize=8, fontweight='bold')


def add_scatter_panel(ax, rows, night_order, colors, xkey, xlabel, title, xoffset):
    panel_x = []
    panel_y = []
    for night in night_order:
        same = [r for r in rows if r['date_obs'] == night]
        xvals = np.array([r[xkey] for r in same], dtype=float)
        yvals = np.array([r['snr_overall'] for r in same], dtype=float)
        good = np.isfinite(xvals) & np.isfinite(yvals)
        xvals = xvals[good]
        yvals = yvals[good]
        panel_x.extend(xvals.tolist())
        panel_y.extend(yvals.tolist())
        if len(xvals):
            ax.scatter(xvals, yvals, color=colors.get(night, 'k'), marker='o', s=55)
    ax.set_xlabel(xlabel)
    ax.set_ylabel('S/N')
    ax.set_title(title)
    ax.grid(alpha=0.2)
    add_colored_date_labels(ax, night_order, colors, panel_x, panel_y)


def compute_order_snr(flux, err, edge_trim=20):
    flux = np.asarray(flux, dtype=float)
    err = np.asarray(err, dtype=float)
    vals = []
    n_orders = min(flux.shape[0], err.shape[0])
    for i in range(n_orders):
        f = flux[i]
        e = err[i]
        if f.shape[-1] > 2 * edge_trim:
            f = f[edge_trim:-edge_trim]
            e = e[edge_trim:-edge_trim]
        gg = np.isfinite(f) & np.isfinite(e) & (e > 0)
        vals.append(float(np.nanmedian(f[gg] / e[gg])) if np.count_nonzero(gg) > 10 else np.nan)
    return np.array(vals, dtype=float)


def gather_rows(base_makee_dir: Path, ccd: str, cache_dir: Path, rv_csv: Path):
    ccd_dir = base_makee_dir / ccd / 'fits'
    suffix = CCD_SUFFIX[ccd]
    valid_exposures = []
    if isinstance(rv_csv, (list, tuple)):
        valid_exposures = list(dict.fromkeys(rv_csv))
    else:
        with Path(rv_csv).open() as f:
            for row in csv.DictReader(f):
                exp = row['exposure']
                if exp not in valid_exposures:
                    valid_exposures.append(exp)
    rows = []
    all_centers = []
    for exp in valid_exposures:
        flux_path = ccd_dir / f'{exp}{suffix}_Flux.fits.gz'
        err_path = ccd_dir / f'{exp}{suffix}_Err.fits.gz'
        if not flux_path.exists():
            flux_path = ccd_dir / f'{exp}{suffix}_Flux.fits'
        if not err_path.exists():
            err_path = ccd_dir / f'{exp}{suffix}_Err.fits'
        if not flux_path.exists() or not err_path.exists():
            continue
        flux, hdr = fits.getdata(flux_path, header=True)
        err = fits.getdata(err_path)
        centers = parse_wv_centers(flux_path)
        order_snr = compute_order_snr(flux, err)
        n = min(len(centers), len(order_snr))
        if n == 0:
            continue
        date_obs = str(hdr.get('DATE-OBS', '')).split('T')[0]
        utc = str(hdr.get('UTC', hdr.get('UT', '00:00:00.00')))
        dt_utc, dt_hst, night_id = parse_utc_to_hst(date_obs, utc)
        row = {
            'exp': exp,
            'date_obs': date_obs,
            'utc': utc,
            'short': exp.split('.')[-2] if '.' in exp else exp.replace('hires', ''),
            'guidfwhm': float(hdr.get('GUIDFWHM', np.nan)),
            'airmass': float(hdr.get('AIRMASS', np.nan)),
            'exptime': float(hdr.get('EXPTIME', np.nan)),
            'dt_utc': dt_utc,
            'dt_hst': dt_hst,
            'night_id': night_id,
            'lambda_centers': centers[:n],
            'order_snr': order_snr[:n],
            'snr_overall': float(np.nanmedian(order_snr[:n])),
        }
        rows.append(row)
        all_centers.extend(list(row['lambda_centers']))
    rows.sort(key=lambda r: (r['date_obs'], r['utc']))
    dimm_cache = {night_id: load_dimm_series(cache_dir, night_id) for night_id in sorted({r['night_id'] for r in rows})}
    for r in rows:
        r['dimm_seeing'], r['dimm_dtsec'], r['dimm_dt'] = nearest_dimm_value(r['dt_hst'], r['night_id'], dimm_cache)
    return rows, build_common_grid(all_centers, tol=5.0)


def write_report_csv(rows, csv_path: Path):
    max_orders = max((len(r['order_snr']) for r in rows), default=0)
    fields = ['exp', 'date_obs', 'utc', 'guidfwhm', 'airmass', 'exptime', 'dimm_seeing', 'snr_overall']
    fields += [f'ord{i+1:02d}' for i in range(max_orders)]
    with csv_path.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for r in rows:
            row = {k: r[k] for k in ['exp', 'date_obs', 'utc', 'guidfwhm', 'airmass', 'exptime', 'dimm_seeing', 'snr_overall']}
            for i, val in enumerate(r['order_snr']):
                row[f'ord{i+1:02d}'] = val
            w.writerow(row)


def safe_night_median(subm):
    if subm.size == 0:
        return np.array([])
    out = np.full(subm.shape[1], np.nan)
    for j in range(subm.shape[1]):
        col = subm[:, j]
        good = np.isfinite(col)
        if np.any(good):
            out[j] = np.median(col[good])
    return out


def make_arm_qa_pdf(rows, common_grid, out_pdf: Path, arm_label: str, object_prefix: str):
    night_order = sorted({r['date_obs'] for r in rows})
    colors = build_colors(night_order)
    mat = np.full((len(rows), len(common_grid)), np.nan)
    for i, r in enumerate(rows):
        for lam, snr in zip(r['lambda_centers'], r['order_snr']):
            j = int(np.argmin(np.abs(common_grid - lam)))
            if abs(common_grid[j] - lam) <= 5.0:
                mat[i, j] = snr
    fig = plt.figure(figsize=(14, 15))
    gs = fig.add_gridspec(4, 1, height_ratios=[1.18, 0.92, 0.05, 1.45], hspace=0.34)
    ax0 = fig.add_subplot(gs[0, 0])
    ax1 = fig.add_subplot(gs[1, 0])
    sub = gs[3, 0].subgridspec(2, 2, hspace=0.34, wspace=0.22)
    ax2 = fig.add_subplot(sub[0, 0])
    ax3 = fig.add_subplot(sub[0, 1])
    ax4 = fig.add_subplot(sub[1, 0])
    ax5 = fig.add_subplot(sub[1, 1])

    im = ax0.imshow(mat, aspect='auto', origin='lower', cmap='viridis', extent=[common_grid.min(), common_grid.max(), -0.5, len(rows)-0.5])
    ax0.set_yticks(np.arange(len(rows)))
    ax0.set_yticklabels([f"{r['date_obs']}  {r['short']}" for r in rows], fontsize=8)
    ax0.set_xlabel('Central wavelength of order (A)')
    ax0.set_title(f'Order-by-order {arm_label} S/N heatmap on the common wavelength grid')
    for i, r in enumerate(rows):
        if i > 0 and rows[i-1]['date_obs'] != r['date_obs']:
            ax0.axhline(i - 0.5, color='white', lw=2)
    cb = fig.colorbar(im, ax=ax0, fraction=0.02, pad=0.01)
    cb.set_label('S/N')

    for night in night_order:
        idx = [i for i, r in enumerate(rows) if r['date_obs'] == night]
        subm = mat[idx]
        for ii in idx:
            ax1.plot(common_grid, mat[ii], color=colors.get(night, 'k'), alpha=0.25, lw=1.2)
        med = safe_night_median(subm)
        ax1.plot(common_grid, med, color=colors.get(night, 'k'), lw=3, label=night)
    ax1.set_title(f'{arm_label.capitalize()} S/N by order on a common wavelength grid')
    ax1.set_xlabel('Central wavelength of order (A)')
    ax1.set_ylabel('S/N')
    ax1.grid(alpha=0.2)
    ax1.legend(frameon=False, ncol=3)

    add_scatter_panel(ax2, rows, night_order, colors, 'guidfwhm', 'GUIDFWHM', 'Guide-camera image quality versus S/N', 0.03)
    add_scatter_panel(ax3, rows, night_order, colors, 'dimm_seeing', 'MKWC DIMM seeing (arcsec)', 'S/N versus MKWC DIMM seeing', 0.015)
    add_scatter_panel(ax4, rows, night_order, colors, 'airmass', 'Airmass', 'S/N versus airmass', 0.004)
    add_scatter_panel(ax5, rows, night_order, colors, 'exptime', 'Exposure time (s)', 'S/N versus exposure time', 8.0)

    summary = []
    for night in night_order:
        same = [r for r in rows if r['date_obs'] == night]
        guid = np.array([r['guidfwhm'] for r in same], dtype=float)
        ov = np.array([r['snr_overall'] for r in same], dtype=float)
        dimm = np.array([r['dimm_seeing'] for r in same], dtype=float)
        guid_txt = 'n/a' if not np.any(np.isfinite(guid)) else f'{np.nanmin(guid):.2f}-{np.nanmax(guid):.2f}'
        dimm_txt = 'n/a' if not np.any(np.isfinite(dimm)) else f'{np.nanmin(dimm):.2f}-{np.nanmax(dimm):.2f}'
        ov_txt = 'n/a' if not np.any(np.isfinite(ov)) else f'{np.nanmedian(ov):.2f}'
        summary.append(f'{night}: N={len(same)}, GUIDFWHM {guid_txt}, DIMM {dimm_txt}, med S/N {ov_txt}')
    fig.suptitle(f'{object_prefix} {arm_label} QA across nights', fontsize=16)
    fig.subplots_adjust(bottom=0.085, top=0.94)
    fig.text(0.015, 0.006, '\n'.join(summary), fontsize=10, va='bottom')
    fig.savefig(out_pdf)
    plt.close(fig)


def generate_object_arm_qa(base_makee_dir, out_dir, cache_dir, rv_csv, object_prefix='object'):
    base_makee_dir = Path(base_makee_dir)
    out_dir = Path(out_dir)
    cache_dir = Path(cache_dir) if cache_dir else DEFAULT_DIMM_CACHE
    rv_csv = rv_csv if isinstance(rv_csv, (list, tuple)) else Path(rv_csv)
    outputs = []
    for ccd in ('ccd1', 'ccd2', 'ccd3'):
        rows, grid = gather_rows(base_makee_dir, ccd, cache_dir, rv_csv)
        if not rows or len(grid) == 0:
            continue
        arm = CCD_LABELS[ccd]
        csv_path = out_dir / f'{object_prefix}_{arm}_snr_report.csv'
        pdf_path = out_dir / f'{object_prefix}_{arm}_snr_common_lambda.pdf'
        write_report_csv(rows, csv_path)
        make_arm_qa_pdf(rows, grid, pdf_path, arm, object_prefix)
        outputs.append((arm, csv_path, pdf_path))
    return outputs
