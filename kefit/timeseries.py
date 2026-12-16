"""
Time series of 0-D quantities from kEFIT runs of one shot (read-only analysis).

Which runs are read (every summary_<tag>.json found):
  - default: output/<shot>/timeseries/ and its subfolders if that folder exists (runs made with
    --out-subdir timeseries or timeseries/<part>, e.g. rampup, flattop, rampdown, read as one
    series); otherwise the runs directly in output/<shot>/ (made without --out-subdir);
  - --folder F: output/<shot>/F/ and its subfolders.
It plots, against
time, the kinetic fit ('kin'), the offline magnetics-only rerun ('mag') and EFIT21 (1 ms):

  Ip and ICRF power (context)      beta_p                beta_N
  li(3) (ITER definition)          li(1) (EFIT's 'ali')  q0
  q95                              R of q = 1 vs the ECE inversion radius
  p0                               magnetics chi^2 and pressure chi^2/point
  TS/TCI scale factor and edge model use

Frames with EFIT error flags or a not-converged iteration are marked with a black x.
Output: timeseries_<shot>.pdf (and .txt with the numbers) in the folder that was read.

Run:  kefit-run --shot 1120207008 --time-range 0.55 1.53 0.02 && kefit-timeseries --shot 1120207008
      or, for a discharge run in parts with --out-subdir timeseries/<part>:
      kefit-timeseries --shot 1120207008
"""
import os
import sys
import json
import glob
import argparse

import numpy as np
import MDSplus
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from .mds import connect
from . import config
from .efit import read_gfile, read_afile, li3, products
from .plots import r_q1_midplane
from .eqtools_ext import CModEFITxxTree


def beta_n(a):
    """beta_N [% m T / MA] from a-file scalars: beta_t [%] * a [m] * |B0| [T] / |Ip| [MA]."""
    return a['betat'] * (a['aout'] / 100) * abs(a['bcentr']) / (abs(a['cpasma']) / 1e6)


def load(shot, folder, recursive=True):
    """Rows for every summary_<shot>_*.json in folder (and its subfolders if recursive)."""
    pattern = os.path.join(folder, '**', f'summary_{shot}_*.json') if recursive else \
        os.path.join(folder, f'summary_{shot}_*.json')
    rows = load_summaries(sorted(glob.glob(pattern, recursive=recursive)))
    if not rows:
        raise SystemExit(f'no summary_{shot}_*.json under {folder}')
    return rows


def load_summaries(paths):
    """Rows (sorted by time) for the given summary_<tag>.json files."""
    rows = []
    for path in paths:
        js = json.load(open(path))
        q, f = js['quality'], js['final']
        files = products(path)                         # from output/ (work/ only for old outputs)
        kin_g, mag_g = read_gfile(files['kin_g']), read_gfile(files['mag_g'])
        a_kin, a_mag = read_afile(files['kin_a']), read_afile(files['mag_a'])
        rows.append({
            't': js['t'], 'part': os.path.basename(os.path.dirname(path)),
            'bad': bool(q['efit_flags']) or not js.get('converged', True),
            'edge': bool(js.get('edge_model')), 'scale': js.get('ts_scale_tci') or 1.0,
            'r_inv': js['r_inv'], 'kin': {
                'betap': a_kin['betap'], 'betan': beta_n(a_kin), 'li3': q['li3'] if 'li3' in q else li3(files['kin_g']),
                'li1': a_kin['ali'], 'q0': float(kin_g['q'][0]), 'q95': q['q95'],
                'r_q1': r_q1_midplane(kin_g), 'p0': q['p0_kPa'], 'chi2_mag': q['chi2_mag'],
                'chi2_p': q['chi2_p_per_ts_point']},
            'mag': {
                'betap': a_mag['betap'], 'betan': beta_n(a_mag), 'li3': q['li3_mag'] if 'li3_mag' in q else li3(files['mag_g']),
                'li1': a_mag['ali'], 'q0': float(mag_g['q'][0]),
                'q95': float(np.interp(0.95, mag_g['psin'], mag_g['q'])), 'r_q1': r_q1_midplane(mag_g),
                'p0': mag_g['pres'][0] / 1e3, 'chi2_mag': a_mag['tsaisq']}})
    return sorted(rows, key=lambda r: r['t'])


def context(shot):
    """Ip [MA] and net ICRF power [MW] vs time (read-only)."""
    c = connect()
    c.openTree('magnetics', shot)
    ip, t_ip = np.asarray(c.get(r'\magnetics::ip').data()), np.asarray(c.get(r'dim_of(\magnetics::ip)').data())
    c.closeAllTrees()
    try:
        c.openTree('cmod', shot)
        node = r'\CMOD::TOP.RF.ANTENNA:RESULTS:PWR_NET_TOT'
        prf, t_rf = np.asarray(c.get(node).data()), np.asarray(c.get(f'dim_of({node})').data())
        c.closeAllTrees()
    except Exception:
        prf, t_rf = np.array([]), np.array([])
    return t_ip, np.abs(ip) / 1e6, t_rf, prf


def efit21(shot, t0, t1):
    e = CModEFITxxTree(shot, tree=config.EFIT_TREE)
    tb = e.getTimeBase()
    m = (tb >= t0) & (tb <= t1)
    return tb[m], {'betap': e.getBetaP()[m], 'li1': e.getLi()[m], 'q0': e.getQ0()[m], 'q95': e.getQ95()[m]}


PANELS = [('betap', r'$\beta_p$'), ('betan', r'$\beta_N$ [% m T/MA]'), ('li3', 'li(3)'),
          ('li1', "li(1) (EFIT 'ali')"), ('q0', r'$q_0$'), ('q95', r'$q_{95}$'),
          ('r_q1', 'R(q=1) at Z=0 [cm]'), ('p0', r'$p_0$ [kPa]'), ('chi2_mag', r'$\chi^2$ magnetics')]


def plot(shot, rows, path):
    t = np.array([r['t'] for r in rows])
    bad = np.array([r['bad'] for r in rows])
    t_ip, ip, t_rf, prf = context(shot)
    t21, e21 = efit21(shot, t.min() - 0.05, t.max() + 0.05)
    parts = sorted({r['part'] for r in rows}, key=lambda p: min(r['t'] for r in rows if r['part'] == p))

    fig, axes = plt.subplots(4, 3, figsize=(15, 13), sharex=True)
    axes = axes.ravel()
    # context: Ip, ICRF, and the time points
    a = axes[0]
    a.plot(t_ip, ip, 'k', lw=1, label='|Ip| [MA]')
    if len(prf):
        a.plot(t_rf, prf, color='C1', lw=0.8, label='P_ICRF [MW]')
    a.plot(t, np.interp(t, t_ip, ip), '|', color='C3', ms=10, label='kEFIT times')
    a.set_ylim(0, max(ip.max(), np.nanmax(prf) if len(prf) else 0) * 1.1)
    a.legend(fontsize=7)
    a.set_title('context', fontsize=9)

    for a, (k, label) in zip(axes[1:], PANELS):
        if k in e21:
            a.plot(t21, e21[k], color='0.6', lw=0.6, label='EFIT21')
        if k == 'r_q1':
            ri = np.array([r['r_inv'] if r['r_inv'] is not None else np.nan for r in rows], float)
            a.plot(t, ri * 100, '*', color='m', ms=7, label='ECE R$_{inv}$ (q=1 constraint)')
        xm = np.array([r['mag'][k] for r in rows], float)
        xk = np.array([r['kin'][k] for r in rows], float)
        if k == 'r_q1':
            xm, xk = xm * 100, xk * 100
        a.plot(t, xm, '.-', color='C0', ms=4, lw=0.7, label='mag (offline rerun)')
        a.plot(t, xk, 'o-', color='C3', ms=3.5, lw=0.9, label='kinetic')
        if bad.any():
            a.plot(t[bad], xk[bad], 'x', color='k', ms=8, label='EFIT flag / not converged')
        # y range from the kEFIT values (EFIT21 has large excursions at the very start and end)
        vals = np.concatenate([xm, xk])
        vals = vals[np.isfinite(vals)]
        lo, hi = vals.min(), vals.max()
        a.set_ylim(lo - 0.08 * (hi - lo + 1e-9), hi + 0.08 * (hi - lo + 1e-9))
        a.set_title(label, fontsize=9)
    axes[1].legend(fontsize=7)
    axes[7].legend(fontsize=7)

    a = axes[10]
    a.plot(t, [r['kin']['chi2_p'] for r in rows], 'o-', color='C3', ms=3.5, lw=0.9)
    a.set_title(r'$\chi^2$/point, pressure (kinetic)', fontsize=9)
    a = axes[11]
    a.plot(t, [r['scale'] for r in rows], 'o-', color='C2', ms=3.5, lw=0.9, label='TS pressure x TCI/TS')
    edge = np.array([r['edge'] for r in rows])
    a.plot(t[edge], np.full(edge.sum(), 1.0), 's', mfc='none', color='C4', ms=6, label='edge model used')
    a.axhline(1, color='0.6', lw=0.5)
    a.legend(fontsize=7)
    a.set_title('TS calibration factor; edge model', fontsize=9)

    for a in axes:
        a.grid(alpha=0.3)
        for i, p in enumerate(parts):              # shade each run part (ramp-up, flat-top, ...)
            tp = [r['t'] for r in rows if r['part'] == p]
            if i % 2 == 0:
                a.axvspan(min(tp) - 0.005, max(tp) + 0.005, color='0.95', zorder=0)
    for a in axes:
        a.set_xlim(t.min() - 0.05, t.max() + 0.05)
    for i, p in enumerate(parts):                  # name the parts on the context panel
        tp = [r['t'] for r in rows if r['part'] == p]
        axes[0].text(np.mean(tp), 0.02, p, ha='center', fontsize=7, color='0.3',
                     transform=axes[0].get_xaxis_transform())
    for a in axes[-3:]:
        a.set_xlabel('t [s]')
    fig.suptitle(f'{shot}: kEFIT time series, {len(rows)} times (TS scaled to TCI; red: kinetic, '
                 f'blue: magnetics-only rerun, grey: EFIT21)', fontsize=11)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def write_table(shot, rows, path):
    keys = ['betap', 'betan', 'li3', 'li1', 'q0', 'q95', 'r_q1', 'p0', 'chi2_mag']
    with open(path, 'w') as fh:
        fh.write(f'# {shot} kEFIT time series: kinetic / magnetics-only rerun\n')
        fh.write('#  t[s]  part      ' + ' '.join(f'{k:>15}' for k in keys) + '  R_inv[cm] scale edge bad\n')
        for r in rows:
            vals = ' '.join(f'{r["kin"][k]:7.3f}/{r["mag"][k]:<7.3f}' if k not in ('p0', 'r_q1') else
                            f'{r["kin"][k] * (100 if k == "r_q1" else 1):7.1f}/{r["mag"][k] * (100 if k == "r_q1" else 1):<7.1f}'
                            for k in keys)
            ri = f'{r["r_inv"] * 100:9.1f}' if r['r_inv'] is not None else '        -'
            fh.write(f'{r["t"]:7.3f}  {r["part"]:<9} {vals} {ri} {r["scale"]:5.2f} {int(r["edge"]):4d} {int(r["bad"]):3d}\n')


def make(shot, summary_paths, pdf_path, txt_path):
    """Time-series figure and table for the given runs (used by kefit-run for its own times)."""
    rows = load_summaries(summary_paths)
    plot(shot, rows, pdf_path)
    write_table(shot, rows, txt_path)
    return len(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--shot', type=int, required=True)
    ap.add_argument('--folder', help='folder under output/<shot>/ to read, with its subfolders (default: '
                                     'timeseries/ if it exists, else the runs directly in output/<shot>/)')
    ap.add_argument('--base-dir', help='folder holding output/ (default: $KEFIT_BASE_DIR, else the current directory)')
    args = ap.parse_args()
    config.set_base_dir(args.base_dir)
    folder, recursive = config.analysis_folder(args.shot, args.folder, 'timeseries')
    print(f'reading runs in {folder}' + (' and its subfolders' if recursive else ''))
    rows = load(args.shot, folder, recursive)
    plot(args.shot, rows, os.path.join(folder, f'timeseries_{args.shot}.pdf'))
    write_table(args.shot, rows, os.path.join(folder, f'timeseries_{args.shot}.txt'))
    print(f'{len(rows)} times -> {folder}/timeseries_{args.shot}.pdf, .txt')


if __name__ == '__main__':
    main()
