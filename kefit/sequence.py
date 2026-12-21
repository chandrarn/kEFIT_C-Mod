"""
Stability of kEFIT reconstructions over consecutive Thomson frames (read-only analysis).

For one shot and one output folder (made by running the pipeline at every TS frame in a
window) this reads the summary_<tag>.json files and the EFIT runs they point to, and writes

  sequence_<shot>.pdf      time traces of beta_p, li(3), q0, psi_N(q=1), p0, chi^2 (magnetics
                           and pressure) for the kinetic fit, the offline magnetics-only rerun
                           ('mag') and EFIT21, with each frame's TS/TCI ratio and frame parity;
                           p(psi_N) and q(psi_N) of every frame overlaid
  sequence_stats_<shot>.txt  the numbers behind the comparison (see below)

Statistics, per quantity, over the frames in the folder:
  jitter     rms of the change between consecutive frames (insensitive to slow trends)
  ratio      jitter(kinetic) / jitter(mag): ~1 means the kinetic fit is as steady as the
             magnetics-only fit; >>1 means the TS data or the fit add frame-to-frame noise
  parity     median(even TS frames) - median(odd TS frames) of the kinetic fit: a value
             comparable to the jitter means the alternating TS laser calibration shows up
  jit. even, jitter of the kinetic fit using only the even (or only the odd) frames, i.e. what
  jit. odd   a series restricted to one TS laser would give (steps are then 2 frames long)

Which folder is read: --subdir S: output/<shot>/S/; default: output/<shot>/sequence/ if it
exists, otherwise the runs directly in output/<shot>/. The figure goes into its
plots/ and the statistics into its logs/.

Run:  kefit-run --shot 1120927019 --time-range 0.95 1.05 0.01 && kefit-sequence --shot 1120927019
"""
import os
import sys
import json
import argparse

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from . import config, thomson
from .efit import read_gfile, read_afile, li3, products
from .eqtools_ext import CModEFITxxTree

# quantities compared: key -> (label, kinetic value from summary, mag value or None)
QUANTITIES = ['betap', 'li3', 'q0', 'psin_q1', 'p0_kPa', 'chi2_mag', 'chi2_p_per_ts_point']
LABELS = {'betap': r'$\beta_p$', 'li3': 'li(3)', 'q0': r'$q_0$', 'psin_q1': r'$\psi_N(q=1)$',
          'p0_kPa': r'$p_0$ [kPa]', 'chi2_mag': r'$\chi^2$ magnetics', 'chi2_p_per_ts_point': r'$\chi^2$/pt pressure'}


def load(shot, folder):
    """One record per time: kinetic and magnetics-only values, profiles, TS frame info."""
    paths = config.find_summaries(folder, shot)
    if not paths:
        raise SystemExit(f'no summary_{shot}_*.json in {folder}')
    ts = thomson.fetch(shot)
    e21 = CModEFITxxTree(shot, tree=config.EFIT_TREE)
    rows = []
    for path in paths:
        js = json.load(open(path))
        q, f = js['quality'], js['final']
        files = products(path)                         # from output/ (work/ only for old outputs)
        kin = read_gfile(files['kin_g'])
        mag = read_gfile(files['mag_g'])
        a_mag = read_afile(files['mag_a'])
        below = np.where(mag['q'] < 1)[0]
        psin_q1_mag = float(np.interp(1.0, mag['q'][:below[-1] + 2], mag['psin'][:below[-1] + 2])) if len(below) else 0.0
        it, t_ts, ratio = thomson.ts_tci_ratio(ts, js['t'], e21)
        rows.append({
            't': js['t'], 'frame': it, 't_ts': t_ts, 'ts_tci': ratio, 'flags': q['efit_flags'],
            'converged': js.get('converged', True), 'p_rise': q['p_max_rise_kPa'],
            'kin': {k: q.get(k) if k != 'li3' else (q['li3'] if 'li3' in q else li3(files['kin_g'])) for k in QUANTITIES},
            'mag': {'betap': a_mag['betap'], 'li3': q['li3_mag'] if 'li3_mag' in q else li3(files['mag_g']),
                    'q0': float(mag['q'][0]), 'psin_q1': psin_q1_mag, 'p0_kPa': mag['pres'][0] / 1e3,
                    'chi2_mag': a_mag['tsaisq'], 'chi2_p_per_ts_point': None},
            'prof_kin': (kin['psin'], kin['pres'] / 1e3, kin['q'])})
    rows.sort(key=lambda r: r['t'])
    return rows, e21


def efit21_traces(e21, t0, t1):
    """EFIT21 beta_p and q0 over [t0, t1] (eqtools; li is EFIT's li(1), so not compared)."""
    tb = e21.getTimeBase()
    m = (tb >= t0) & (tb <= t1)
    return tb[m], {'betap': e21.getBetaP()[m], 'q0': e21.getQ0()[m]}


def jitter(x):
    x = np.asarray([v for v in x if v is not None], float)
    return float(np.sqrt(np.mean(np.diff(x) ** 2))) if len(x) > 2 else np.nan


def statistics(rows):
    out = {}
    parity = np.array([r['frame'] % 2 for r in rows])
    for k in QUANTITIES:
        xk = np.array([r['kin'][k] for r in rows], float)
        xm = [r['mag'][k] for r in rows]
        jk, jm = jitter(xk), jitter(xm) if xm[0] is not None else np.nan
        even, odd = xk[parity == 0], xk[parity == 1]
        par = float(np.median(even) - np.median(odd)) if len(even) and len(odd) else np.nan
        out[k] = {'mean_kin': float(np.mean(xk)), 'jitter_kin': jk, 'jitter_mag': jm,
                  'ratio': jk / jm if jm and np.isfinite(jm) and jm > 0 else np.nan, 'parity': par,
                  'jitter_even': jitter(even), 'jitter_odd': jitter(odd)}
    return out


def plot(shot, rows, e21, stats, path, title_extra=''):
    t = np.array([r['t'] for r in rows])
    even = np.array([r['frame'] % 2 == 0 for r in rows])
    t21, tr21 = efit21_traces(e21, t.min() - 0.02, t.max() + 0.02)
    fig = plt.figure(figsize=(14, 11))
    gs = fig.add_gridspec(4, 4)
    axes = [fig.add_subplot(gs[i // 4, i % 4]) for i in range(8)]

    # TS/TCI of each frame (the cause we are testing for)
    a = axes[0]
    ratio = np.array([r['ts_tci'] for r in rows])
    a.plot(t[even], ratio[even], 'o', color='C0', label='even TS frame')
    a.plot(t[~even], ratio[~even], 's', color='C1', label='odd TS frame')
    a.axhspan(*config.TS_TCI_RANGE, color='0.9', zorder=0)
    a.axhline(1, color='0.5', lw=0.6)
    a.set_title('TS / TCI line density', fontsize=9)
    a.legend(fontsize=7)

    for a, k in zip(axes[1:], QUANTITIES):
        xk = np.array([r['kin'][k] for r in rows], float)
        a.plot(t, xk, '-', color='C3', lw=0.8)
        a.plot(t[even], xk[even], 'o', color='C3', ms=5, label='kinetic (even frame)')
        a.plot(t[~even], xk[~even], 's', color='C3', ms=5, mfc='none', label='kinetic (odd frame)')
        if rows[0]['mag'][k] is not None:
            a.plot(t, [r['mag'][k] for r in rows], 'D--', color='C0', ms=3, lw=0.8, label='mag (offline rerun)')
        if k in tr21:
            a.plot(t21, tr21[k], color='k', lw=0.6, alpha=0.6, label='EFIT21 (1 ms)')
        bad = np.array([bool(r['flags']) or not r['converged'] or r['p_rise'] > 1.0 for r in rows])
        if bad.any():
            a.plot(t[bad], xk[bad], 'x', color='k', ms=9, label='EFIT flag / p rise > 1 kPa')
        s = stats[k]
        a.set_title(f'{LABELS[k]}: jitter kin {s["jitter_kin"]:.3g}'
                    + (f', mag {s["jitter_mag"]:.3g}' if np.isfinite(s['jitter_mag']) else '')
                    + f'; even-odd {s["parity"]:+.3g}', fontsize=8)
    axes[1].legend(fontsize=6)
    for a in axes:
        a.set_xlabel('t [s]')
        a.grid(alpha=0.3)

    # profiles of every frame
    cmap = plt.get_cmap('viridis')
    ap, aq = fig.add_subplot(gs[2:, :2]), fig.add_subplot(gs[2:, 2:])
    for i, r in enumerate(rows):
        psin, p, q = r['prof_kin']
        col = cmap(i / max(1, len(rows) - 1))
        ls = '-' if r['frame'] % 2 == 0 else '--'
        ap.plot(psin, p, ls, color=col, lw=1, label=f'{r["t"]:.3f} s (TS/TCI {r["ts_tci"]:.2f})')
        aq.plot(psin, q, ls, color=col, lw=1)
    ap.set_xlabel(r'$\psi_N$'); ap.set_ylabel('p [kPa]'); ap.grid(alpha=0.3)
    ap.set_title('kinetic p($\\psi_N$), every frame (solid: even TS frame, dashed: odd)', fontsize=9)
    ap.legend(fontsize=6, ncol=2)
    aq.set_xlabel(r'$\psi_N$'); aq.set_ylabel('q'); aq.grid(alpha=0.3)
    aq.axhline(1, color='0.5', lw=0.6)
    aq.set_ylim(0.5, 6)
    aq.set_title('kinetic q($\\psi_N$), every frame', fontsize=9)
    fig.suptitle(f'{shot}: kEFIT over consecutive TS frames {t.min():.3f}-{t.max():.3f} s {title_extra}', fontsize=11)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def write_stats(shot, rows, stats, path):
    with open(path, 'w') as fh:
        fh.write(f'{shot}: {len(rows)} frames {rows[0]["t"]:.3f}-{rows[-1]["t"]:.3f} s\n')
        fh.write('frames: ' + ', '.join(f'{r["t"]:.3f}({"e" if r["frame"] % 2 == 0 else "o"},{r["ts_tci"]:.2f})'
                                       for r in rows) + '\n')
        n_bad = sum(bool(r['flags']) or not r['converged'] for r in rows)
        n_rise = sum(r['p_rise'] > 1.0 for r in rows)
        fh.write(f'frames with EFIT flags or not converged: {n_bad}; with p rise > 1 kPa: {n_rise}\n')
        fh.write(f'{"quantity":>22} {"mean kin":>10} {"jitter kin":>11} {"jitter mag":>11} {"ratio":>6} '
                 f'{"even-odd":>9} {"jit. even":>10} {"jit. odd":>9}\n')
        for k, s in stats.items():
            fh.write(f'{k:>22} {s["mean_kin"]:10.4g} {s["jitter_kin"]:11.3g} {s["jitter_mag"]:11.3g} '
                     f'{s["ratio"]:6.2f} {s["parity"]:+9.3g} {s["jitter_even"]:10.3g} {s["jitter_odd"]:9.3g}\n')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--shot', type=int, required=True)
    ap.add_argument('--subdir', help='folder under output/<shot>/ to read (default: sequence/ if it exists, '
                                     'else the runs directly in output/<shot>/)')
    ap.add_argument('--tci-range', type=float, nargs=2, metavar=('LO', 'HI'),
                    help='use only the frames whose TS/TCI is in [LO, HI] (what --ts-frames agree would keep); '
                         'outputs get the suffix _tci<LO>-<HI>')
    ap.add_argument('--base-dir', help='folder holding output/ (default: $KEFIT_BASE_DIR, else the current directory)')
    args = ap.parse_args()
    config.set_base_dir(args.base_dir)
    folder, _ = config.analysis_folder(args.shot, args.subdir, 'sequence')
    print(f'reading runs in {folder}')
    rows, e21 = load(args.shot, folder)
    label = os.path.relpath(folder, os.path.join(config.OUTPUT_DIR, str(args.shot)))
    label = f'output/{args.shot}' if label == '.' else label
    suffix, note = '', f'({label})'
    if args.tci_range:
        lo, hi = args.tci_range
        rows = [r for r in rows if lo <= r['ts_tci'] <= hi]
        suffix, note = f'_tci{lo:g}-{hi:g}', f'({label}, only frames with TS/TCI {lo:g}-{hi:g})'
        if len(rows) < 3:
            raise SystemExit(f'only {len(rows)} frames with TS/TCI in {lo:g}-{hi:g}')
    stats = statistics(rows)
    plot(args.shot, rows, e21, stats, config.out_path(folder, 'plots', f'sequence_{args.shot}{suffix}.pdf'), note)
    stats_path = config.out_path(folder, 'logs', f'sequence_stats_{args.shot}{suffix}.txt')
    write_stats(args.shot, rows, stats, stats_path)
    print(open(stats_path).read())


if __name__ == '__main__':
    main()
