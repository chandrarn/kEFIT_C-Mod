"""
kefit-run: kinetic EFIT reconstructions for C-Mod, offline, from the Thomson pressure and the
ECE sawtooth inversion radius. See README.md.

  kefit-run --shot 1140701023 --times 0.96 1.0 1.04
  kefit-run --shot 1140701023 --times 1.76 1.8 1.84 --edge-model on          (ramp-down)
  kefit-run --shot 1120207008 --time-range 0.55 1.53 0.02 --ts-scale-tci --jobs 8   (time series)

Steps for each shot:
  0. safety: confirm EFIT can be run with no network (unshare/bwrap, verified), and back up
     the EFIT21 and EFIT01 trees of the shot (read-only) unless <base>/backup/ has them
  1. k-files with IDL (k-file generation only; reads EFIT21 and Thomson from MDS+)
  2. Thomson frame check against the interferometer (warning only)
  3. sawtooth crashes and inversion radius from ECE
  4. per time: magnetics-only EFIT, then the kinetic fit with q = 1 at R_inv (iterated),
     optionally followed by the edge model
  5. outputs in <base>/output/<shot>/ (plots/, eqdsk/ and logs/), including sawtooth_check_*.pdf when q = 1 was constrained
  6. safety: compare EFIT21/EFIT01 with the backup (always, also after an error); any changed
     record or new data is reported loudly and the exit code is 2
Nothing is written to MDS+.
"""
import os
import sys
import shutil
import argparse
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import MDSplus

from .mds import connect
from . import config, thomson, sawtooth, console
from .console import info, always
from . import backup as backup_efit_trees
from .kfiles import generate_kfiles, kfile_names, ms_of, why_missing
from .efit import network_is_isolated, isolation_command, read_gfile, afile_of
from .kinetic import fit_time, quality, save_json, edge_filter
from .plots import eq_from_efit21, pressure_points, plot_final, r_q1_midplane, plot_sawtooth_check
from .eqtools_ext import CModEFITxxTree

# trees a mistaken run could write to: base k-files inherit MDS_TREE='efit21', and
# run_efitkts sets MDS_TREE='efit01' in the kinetic k-files
PROTECTED_TREES = ['efit21', 'efit01']


def backup_trees(shot):
    """Back up the protected EFIT trees of this shot (read-only) unless already backed up.
    Returns {tree: 'created' | 'existing' | 'no tree'}."""
    status = {}
    console.start_bar('MDS+ backup', len(PROTECTED_TREES))
    for tree in PROTECTED_TREES:
        status[tree] = backup_efit_trees.ensure_backup(tree, shot)
        info(f'  MDS+ backup {tree.upper()} {shot}: {status[tree]} ({config.BACKUP_DIR}/{tree}_{shot}.pkl)')
        console.step_bar()
    console.end_bar()
    return status


def check_trees(shot, status):
    """Compare the protected trees with their backups; loud message and False on any change, or
    if a backup this run relied on has disappeared (it can then not be verified)."""
    all_ok = True
    for tree in PROTECTED_TREES:
        r = backup_efit_trees.check_unchanged(tree, shot)
        if r['missing_backup']:
            if status.get(tree) in ('created', 'existing'):
                all_ok = False
                always(f'  MDS+ CHECK NOT POSSIBLE for {tree.upper()} {shot}: its backup '
                       f'{config.BACKUP_DIR}/{tree}_{shot}.pkl has disappeared during the run. Check the tree '
                       f'by other means (e.g. kefit-backup on a copy made elsewhere) before relying on it.')
            else:
                info(f'  MDS+ check {tree.upper()} {shot}: this shot has no {tree.upper()} tree, nothing to compare')
            continue
        if r['ok']:
            info(f'  MDS+ check {tree.upper()} {shot}: OK, {r["n_same"]}/{r["n_saved"]} records '
                 f'byte-identical to the backup, no new data')
        else:
            all_ok = False
            always('\n' + '!' * 78)
            always(f'  MDS+ CHECK FAILED for {tree.upper()} {shot}: {len(r["changed"])} records changed, '
                   f'{len(r["new"])} nodes with new data since the backup')
            for path in (r['changed'] + r['new'])[:20]:
                always(f'     {path}')
            always(f'  The original records are in {config.BACKUP_DIR}/{tree}_{shot}.pkl (see kefit/backup.py '
                   f'for how to restore). Stop and investigate before running anything else.')
            always('!' * 78 + '\n')
    return all_ok


def rf_power(shot, t):
    """Net ICRF power [MW] averaged over t +- 10 ms (for the figure title only; nan if missing)."""
    try:
        conn = connect()
        conn.openTree('cmod', shot)
        node = r'\CMOD::TOP.RF.ANTENNA:RESULTS:PWR_NET_TOT'
        p, tt = np.asarray(conn.get(node).data()), np.asarray(conn.get(f'dim_of({node})').data())
        conn.closeAllTrees()
        return float(np.mean(p[abs(tt - t) < 0.01]))
    except Exception:
        return np.nan


def time_range(start, end, dt):
    """Times start, start+dt, ... up to and including end (rounded to 0.1 ms)."""
    if dt <= 0 or end < start:
        raise SystemExit('--time-range needs END >= START and DT > 0')
    return [float(x) for x in np.round(np.arange(start, end + dt / 2, dt), 4)]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--shot', type=int, required=True)
    when = ap.add_mutually_exclusive_group(required=True)
    when.add_argument('--times', type=float, nargs='+', help='times in s')
    when.add_argument('--time-range', type=float, nargs=3, metavar=('START', 'END', 'DT'),
                      help='times START, START+DT, ... END in s (e.g. 0.55 1.53 0.02). Tip: with 100 Hz '
                           'Thomson, a DT that is a multiple of 0.01 s puts every time on its own TS frame')
    ap.add_argument('--timeseries', action='store_true',
                    help='also make the time-series plot for --times runs (always made with --time-range)')
    ap.add_argument('--keep-backup', action='store_true',
                    help='keep the EFIT21/EFIT01 tree backups made by this run (about 100 MB per shot) '
                         'after the final check. Default: they are deleted once the check has passed')
    ap.add_argument('--base-dir', help='write data/, backup/, work/ and output/ under this folder '
                                       '(default: $KEFIT_BASE_DIR, else the current directory)')
    ap.add_argument('--jobs', type=int, default=1,
                    help='number of times processed in parallel (IDL k-files and EFIT fits; default 1)')
    ap.add_argument('--edge-model', nargs='?', const='on', default='auto', choices=['off', 'on', 'auto'],
                    help='replace the TS points beyond psi_m by a monotone edge model: on (ramp-down; '
                         '"--edge-model" alone), off, or auto (default: decided for each time; used where '
                         f'the plain fit is non-monotonic by more than {config.EDGE_AUTO_RISE:g} kPa, unless '
                         'the model misses the TS points it replaces, e.g. a pedestal)')
    ap.add_argument('--psi-m', type=float, default=config.EDGE_PSI_M,
                    help=f'start of the edge model in psi_N (default {config.EDGE_PSI_M})')
    ap.add_argument('--q1-weight', type=float, default=config.Q1_WEIGHT,
                    help=f'FWTXXQ, weight of q = 1 at the inversion radius (default {config.Q1_WEIGHT:g})')
    ap.add_argument('--ts-frames', default='nearest', choices=['nearest', 'agree'],
                    help='nearest: use the TS frame nearest each time (default); agree: move each time to '
                         'the nearest TS frame (within 2 frames) whose TS/TCI is inside --ts-tci-range')
    ap.add_argument('--ts-tci-range', type=float, nargs=2, default=list(config.TS_TCI_RANGE), metavar=('LO', 'HI'),
                    help=f'accepted TS/TCI range (default {config.TS_TCI_RANGE[0]} {config.TS_TCI_RANGE[1]})')
    ap.add_argument('--ts-scale-tci', action='store_true',
                    help='scale each frame\'s TS pressure points by TCI/TS (density calibrated to the interferometer)')
    ap.add_argument('--work-subdir', default='',
                    help='use work/<shot>/<subdir>/ for k-files and EFIT runs; needed to run several '
                         'invocations for the SAME shot in parallel (IDL/EFIT write fixed-name files)')
    ap.add_argument('--out-subdir', default='',
                    help='write outputs to output/<shot>/<subdir>/ (e.g. for tests of non-default settings)')
    ap.add_argument('--rerun', action='store_true', help='delete earlier EFIT runs for these times first')
    ap.add_argument('-q', '--quiet', action='store_true', default=True,
                    help='print only warnings, the result and (on a terminal) the progress bars (the default)')
    ap.add_argument('-v', '--verbose', dest='quiet', action='store_false',
                    help='print the details of every step and time')
    args = ap.parse_args()
    console.quiet = args.quiet
    shot = args.shot
    times = args.times if args.times else time_range(*args.time_range)
    config.set_base_dir(args.base_dir)
    config.Q1_WEIGHT = args.q1_weight
    args.jobs = max(1, args.jobs)

    always(f'kEFIT pipeline: shot {shot}, {len(times)} times {times[0]}-{times[-1]} s, output under '
           f'{config.BASE_DIR}, {args.jobs} parallel job(s)')
    info(f'  edge model: {args.edge_model} '
         f'(psi_N > {args.psi_m:g}), q=1 weight {args.q1_weight:g}, TS frames: {args.ts_frames}'
         + (f' (TS/TCI {args.ts_tci_range[0]:g}-{args.ts_tci_range[1]:g})' if args.ts_frames == 'agree' else '')
         + (', TS scaled to TCI' if args.ts_scale_tci else ''))
    if not network_is_isolated():
        raise SystemExit('ABORT: none of `unshare -rn`, `unshare -Un`, `bwrap --unshare-net` isolates the '
                         'network on this machine; EFIT would not be offline (see README, Requirements)')
    info(f'  offline EFIT confirmed: no network inside `{" ".join(isolation_command())}`')

    # MDS+ safety net: back up before anything reads the trees, verify at the end (always).
    # The backup is marked as in use first, so that a parallel run of the same shot that finishes
    # earlier does not delete it.
    markers = [backup_efit_trees.register_use(tree, shot) for tree in PROTECTED_TREES]
    try:
        status = backup_trees(shot)
        for tree, st in status.items():
            if st == 'created':                  # made by this run: temporary unless --keep-backup
                backup_efit_trees.mark_temporary(tree, shot, not args.keep_backup)
            elif st == 'existing' and args.keep_backup:
                backup_efit_trees.mark_temporary(tree, shot, False)
    except BaseException as err:                 # release the markers whatever went wrong
        console.end_bar()
        for m in markers:
            backup_efit_trees.release_use(m)
        if isinstance(err, RuntimeError):
            raise SystemExit(f'ABORT: {err}')
        raise
    ok = False
    try:
        run(args, shot, times)
    finally:
        console.end_bar()                        # after an error a bar may still be open
        info()
        ok = check_trees(shot, status)
        for m in markers:
            backup_efit_trees.release_use(m)
        cleanup_backups(shot, status, ok, args.keep_backup, markers)
        if not ok:
            sys.exit(2)
        if args.quiet:                           # otherwise reported per tree above
            always('  MDS+ check: OK, EFIT21/EFIT01 unchanged')


def cleanup_backups(shot, status, ok, keep, markers):
    """After the final check (this run's in-use markers already released): delete temporary backups
    (made by a kefit-run without --keep-backup), unless the check failed (the backup is what you
    would restore from; it is then made permanent) or another run of the shot still uses them (the
    last run to finish deletes them). Backups kept on purpose (--keep-backup, kefit-backup, or
    made before temporary backups existed) are never deleted."""
    for tree, st in status.items():
        if st == 'no tree':
            continue
        where = f'{config.BACKUP_DIR}/{tree}_{shot}.pkl'
        if not backup_efit_trees.is_temporary(tree, shot):
            if os.path.exists(where):
                info(f'  MDS+ backup {tree.upper()} {shot}: kept in {where}'
                     + (' (--keep-backup)' if keep else ' (a permanent backup)'))
        elif not ok:
            backup_efit_trees.mark_temporary(tree, shot, False)
            always(f'  MDS+ backup {tree.upper()} {shot}: KEPT because the check failed ({where})')
        elif backup_efit_trees.in_use_by_others(tree, shot):
            info(f'  MDS+ backup {tree.upper()} {shot}: kept for now, another run of this shot is using it '
                 f'(the last run to finish deletes it)')
        else:
            backup_efit_trees.delete_backup(tree, shot)
            info(f'  MDS+ backup {tree.upper()} {shot}: deleted after the successful check '
                 f'(use --keep-backup to keep it)')


def run(args, shot, times):
    work = os.path.join(config.WORK_DIR, str(shot), args.work_subdir)
    out = os.path.join(config.OUTPUT_DIR, str(shot), args.out_subdir)
    os.makedirs(out, exist_ok=True)
    e21 = CModEFITxxTree(shot, tree=config.EFIT_TREE)
    ts = thomson.fetch(shot)
    lo, hi = args.ts_tci_range

    # times without a plasma (no EFIT21 there) are skipped; skipped = {time: reason}
    tb_efit = e21.getTimeBase()
    skipped = {t: f'outside the plasma: EFIT21 covers {tb_efit[0]:.3f}-{tb_efit[-1]:.3f} s'
               for t in times if not tb_efit[0] - 0.0005 <= t <= tb_efit[-1] + 0.0005}
    times = [t for t in times if t not in skipped]
    for t, reason in skipped.items():
        always(f'  WARNING: t = {t} s skipped, {reason}')
    if not times:
        raise SystemExit('no times left')

    # 2a. --ts-frames agree: move each time to the nearest TS frame that agrees with the TCI
    #     (before the k-files, which are made for the final times)
    if args.ts_frames == 'agree':
        new_times = []
        for t in times:
            t_ts, ratio = thomson.agreeing_frame(ts, t, e21, (lo, hi))
            if t_ts is None:
                always(f'  t = {t} s: no TS frame within 2 frames has TS/TCI in {lo:g}-{hi:g} '
                       f'(nearest: {ratio:.2f}); time dropped')
                continue
            t_new = round(t_ts, 3)            # ms precision: get_ts_pressure takes the nearest frame
            if t_new in new_times:
                always(f'  t = {t} s -> TS frame at {t_ts:.4f} s, already used; time dropped')
                continue
            if abs(t_new - t) > 1e-6:
                always(f'  t = {t} s -> {t_new} s (TS frame at {t_ts:.4f} s, TS/TCI {ratio:.2f})')
            new_times.append(t_new)
        times = new_times
        if not times:
            raise SystemExit('no times left after --ts-frames agree')

    # 1. k-files
    kdir = os.path.join(work, 'kfiles')
    kfiles = make_kfiles(shot, times, kdir, args.jobs)
    for t in times:
        if t not in kfiles:
            skipped[t] = why_missing(shot, t, kdir)
            always(f'  WARNING: t = {t} s skipped, {skipped[t]}')
    times = [t for t in times if t in kfiles]
    if not times:
        raise SystemExit('no k-files could be made for any of the times')

    # 2. Thomson frame check (and --ts-scale-tci: rescale the TS pressure to the interferometer)
    ts_scale = {}
    for t in times:
        it, t_ts, ratio = thomson.ts_tci_ratio(ts, t, e21)
        flag = '' if lo <= ratio <= hi else \
            '   <-- WARNING: TS density disagrees with the interferometer; see --ts-frames / --ts-scale-tci'
        (always if flag else info)(f'  TS frame {it} at {t_ts:.4f} s for t = {t} s: TS/TCI = {ratio:.2f}{flag}')
        if args.ts_scale_tci and not (np.isfinite(ratio) and ratio > 0):
            always(f'      WARNING: t = {t} s: no valid TS/TCI ratio for this frame: TS pressure NOT scaled')
        elif args.ts_scale_tci:
            base, kin = kfiles[t]
            kfiles[t] = (base, thomson.scale_kfile_to_tci(kin, os.path.join(work, 'kfiles_tci'), ratio))
            ts_scale[t] = 1.0 / ratio
            info(f'      TS pressure scaled by TCI/TS = {1.0 / ratio:.3f}')

    # 3. sawteeth
    sd = sawtooth.fetch(shot)
    tb, rmag = e21.getTimeBase(), e21.getMagR()
    crash_t = sawtooth.detect_crashes(sd, lambda tt: np.interp(tt, tb, rmag))
    if len(crash_t):
        info(f'  {len(crash_t)} sawtooth crashes detected (last at {crash_t[-1]:.3f} s)')
    else:
        always('  WARNING: no sawtooth crashes detected on ECE: the fits run without the q = 1 constraint')

    # 4. fits. With --edge-model auto each time decides for itself (see fit_time). Neighbouring
    #    times fitted with and without the edge model can differ a little for that reason alone;
    #    'on' or 'off' gives one model throughout.
    edge_tag = {'off': '', 'on': f'_edge{args.psi_m:g}', 'auto': f'_auto{args.psi_m:g}'}[args.edge_model]
    def fit_one(t):
        """One time: (t, (result, R_inv) or None, log lines). Runs in a worker thread; each time
        has its own run folder, so times are independent."""
        lines = []
        # one run directory per time and setting, so different settings never share runs
        wdir = os.path.join(work, f'{ms_of(t):05d}' + edge_tag + ('_tci' if args.ts_scale_tci else '')
                            + (f'_fwtxxq{args.q1_weight:g}' if args.q1_weight != 1.0 else ''))
        if args.rerun and os.path.isdir(wdir):
            shutil.rmtree(wdir)
        r_axis = float(np.interp(t, tb, rmag))
        r_inv, n_crash = sawtooth.inversion_radius(crash_t, sd, t, r_axis)
        lines.append(f'\n  t = {t} s: ECE inversion radius {r_inv*100:.1f} cm ({n_crash} crashes)')
        try:
            res = fit_time(shot, t, kfiles[t], r_inv, wdir, edge=args.edge_model, psi_m=args.psi_m, log=lines.append)
            return t, (res, r_inv), lines
        except RuntimeError as err:              # e.g. EFIT 'Problem in Decomposition': no g-file
            lines.append(f'    WARNING: t = {t} s skipped, EFIT failed: {err}')
            return t, None, lines

    # args.jobs times at once; the log of each time is printed in one piece
    fits = {}
    console.start_bar('EFIT fits', len(times))
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for t, result, lines in pool.map(fit_one, times):
            if args.quiet:                       # keep only the warnings of this time
                lines = [line for line in lines if 'WARNING' in line]
            if lines:
                always('\n'.join(lines))
            console.step_bar()
            if result is not None:
                fits[t] = result
    console.end_bar()
    failed = [t for t in times if t not in fits]             # EFIT failures (warned about above)
    times = [t for t in times if t in fits]
    if not times:
        raise SystemExit(f'EFIT failed at every time: {failed}')
    if args.edge_model == 'auto':
        used = [t for t in times if fits[t][0]['edge_model']]
        if used:
            always(f'\n  edge model auto: used at {len(used)} of {len(times)} times: {used} s')

    # 5. outputs, in out/plots, out/eqdsk and out/logs
    out_path = lambda kind, name: config.out_path(out, kind, name)
    out_rel = os.path.relpath(out, config.BASE_DIR)
    rows, saw_fits = [], []
    console.start_bar('Output files', len(times))
    for t in times:
        ms = ms_of(t)
        res, r_inv = fits[t]
        qual = quality(res, kfiles[t][1])
        res['quality'] = qual
        res['ts_frames'], res['ts_scale_tci'] = args.ts_frames, ts_scale.get(t)

        # copy the products of the final EFIT run, and of the magnetics-only run it is compared
        # with, to output/ (so that output/ is self-contained and work/ can be deleted)
        f = res['final']
        tag = f'{shot}_{ms:05d}'
        gname = f'gEQDSK_kEFIT_{tag}'
        shutil.copy(f['gfile'], out_path('eqdsk', gname))
        shutil.copy(afile_of(f['gfile']), out_path('eqdsk', f'aEQDSK_kEFIT_{tag}'))
        shutil.copy(res['mag_gfile'], out_path('eqdsk', f'gEQDSK_mag_{tag}'))
        shutil.copy(afile_of(res['mag_gfile']), out_path('eqdsk', f'aEQDSK_mag_{tag}'))
        kq = [n for n in os.listdir(f['rundir']) if n.startswith('qx')][0]   # final k-file (with our entries)
        shutil.copy(os.path.join(f['rundir'], kq), out_path('eqdsk', f'kfile_kEFIT_{tag}'))
        save_json(out_path('logs', f'summary_{tag}.json'), res)

        eqs = {'EFIT21': eq_from_efit21(e21, t), 'mag': read_gfile(res['mag_gfile']),
               'kin': read_gfile(f['gfile'])}
        pts = pressure_points(os.path.join(f['rundir'], kq), eqs['kin'], edge_filter(open(kfiles[t][1]).read()))
        sub = "kin: /realr, filtered TS, q=1 at ECE R$_{inv}$, p'(0)=p(1)=p'(1)=0"
        if res['edge_model']:                         # the edge stage was used (on, or auto and needed)
            sub += f', monotone edge model beyond $\\psi_N$={args.psi_m:g}'
        if args.ts_scale_tci:
            sub += (f', TS x TCI/TS = {ts_scale[t]:.2f}' if t in ts_scale else ', TS not scaled (no TS/TCI)')
        plot_final(out_path('plots', f'final_{tag}.pdf'), shot, ms, eqs, pts, r_inv,
                   rf_power(shot, t), sub, alpha=f.get('edge_alpha'))
        info(f'  -> {out_rel}/eqdsk/{gname}, plots/final_{tag}.pdf')
        info('     ' + ', '.join(f'{k} {v:.3g}' if isinstance(v, float) else f'{k} {v}' for k, v in qual.items()))
        # warnings: anything that should make you look at final_<tag>.pdf before using the result
        problems = []
        if any(fl.startswith(('Error #19', 'Error #1,', 'Error #4')) for fl in qual['efit_flags']):
            problems.append('EFIT did not converge / poor fit (' + '; '.join(qual['efit_flags']) + ')')
        if qual['p_max_rise_kPa'] > 1.0:
            problems.append(f'pressure not monotonic (rises by {qual["p_max_rise_kPa"]:.1f} kPa)')
        if qual['p_min_kPa'] < -0.1:
            problems.append(f'negative pressure ({qual["p_min_kPa"]:.2f} kPa)')
        if not res['converged']:
            # say which iteration did not settle: the q = 1 location, or (edge stage) the edge model
            last = f
            q1_ok = last['siwantq'] is None or abs(last['psin_rinv_out'] - last['siwantq']) < config.TOL_PSI
            what = 'edge model (p_m, alpha still changing; q = 1 location converged)' if q1_ok else 'q = 1 location'
            problems.append(f'{what} not converged in {config.MAX_IT} EFIT runs')
        if res['r_inv'] is not None and abs(qual['q_at_rinv'] - 1) > 0.05:
            problems.append(f'q at the inversion radius is {qual["q_at_rinv"]:.3f}')
        for msg in problems:
            hint = ''
            if 'pressure' in msg and args.edge_model == 'off':
                hint = '  -> consider --edge-model auto (see README.md)'
            elif 'pressure' in msg and not res['edge_model'] and res['edge_misfit'] is not None:
                hint = (f' (edge model tried, but it misses the edge TS points: chi2 {res["edge_misfit"]:.1f} '
                        'per point)')
            always(f'     WARNING: t = {t} s: {msg}{hint}')
        rows.append((t, res['edge_model'], f['stage'], f['it'], r_inv, qual))
        saw_fits.append((t, r_inv, r_q1_midplane(eqs['kin'])))
        console.step_bar()
    console.end_bar()

    # sawtooth sanity check for the times of this invocation (only if q = 1 was constrained)
    if any(np.isfinite(ri) for _, ri, _ in saw_fits):
        ms_all = sorted(ms_of(t) for t in times)
        name = f'sawtooth_check_{shot}_{ms_all[0]:05d}' + (f'-{ms_all[-1]:05d}' if len(ms_all) > 1 else '') + '.pdf'
        plot_sawtooth_check(out_path('plots', name), shot, sd, crash_t, tb, rmag, saw_fits,
                            config.SAWTOOTH_WINDOW)
        info(f'\n  -> {out_rel}/plots/{name}')
    else:
        info('\n  no ECE inversion radius at any time: no q = 1 constraint, no sawtooth_check plot')

    # time series of this run's times: with --time-range, or --times plus --timeseries (and two or
    # more times fitted); kefit-timeseries can combine several runs. Every time also has its own
    # final_<tag>.pdf (kinetic vs magnetics-only vs EFIT21).
    if (args.time_range or args.timeseries) and len(times) >= 2:
        ms_all = sorted(ms_of(t) for t in times)
        name = f'timeseries_{shot}_{ms_all[0]:05d}-{ms_all[-1]:05d}'
        try:
            from . import timeseries
            n = timeseries.make(shot, [out_path('logs', f'summary_{shot}_{ms:05d}.json') for ms in ms_all],
                                out_path('plots', name + '.pdf'), out_path('logs', name + '.txt'))
            info(f'  -> {out_rel}/plots/{name}.pdf, logs/{name}.txt ({n} times)')
        except Exception as err:                  # a plotting problem must not lose the fits
            always(f'  WARNING: time-series plot failed ({type(err).__name__}: {err}); '
                   f'run kefit-timeseries to retry')

    # summary table for this invocation (appended)
    with open(out_path('logs', 'summary.txt'), 'a') as fh:
        for t, edge, stage, it, r_inv, q in rows:
            q_inv = f'{q["q_at_rinv"]:.3f}' if q['q_at_rinv'] is not None else '-'   # '-': no q = 1 constraint
            fh.write(f'{shot} t={t:.3f}s edge={"psi_m=%.2f" % args.psi_m if edge else "off"} '
                     f'fwtxxq={args.q1_weight:g} '
                     f'final={stage}_it{it} R_inv={r_inv*100:.1f}cm q(R_inv)={q_inv} '
                     f'q0={q["q0"]:.3f} psiN(q=1)={q["psin_q1"]:.3f} q95={q["q95"]:.2f} '
                     f'betap={q["betap"]:.3f} li={q["li"]:.2f} chi2_mag={q["chi2_mag"]:.2f} '
                     f'chi2_p/pt={q["chi2_p_per_ts_point"]:.2f} p0={q["p0_kPa"]:.1f}kPa '
                     f'p_min={q["p_min_kPa"]:.2f}kPa max_rise={q["p_max_rise_kPa"]:.2f}kPa '
                     f'flags={";".join(q["efit_flags"]) or "-"}\n')
        for t in failed:
            fh.write(f'{shot} t={t:.3f}s FAILED: EFIT produced no equilibrium (see work/ logfile)\n')
        for t, reason in skipped.items():
            fh.write(f'{shot} t={t:.3f}s SKIPPED: {reason}\n')
    if failed:
        always(f'\n  WARNING: no equilibrium at {failed} s (EFIT failed); the other times are fine')
    always(f'\n  {len(times)} of {len(times) + len(failed) + len(skipped)} times fitted, output in {out} (plots/, eqdsk/, logs/; numbers in logs/summary.txt)')


def make_kfiles(shot, times, kdir, jobs):
    """k-files in kdir; returns {t: (base k-file, kinetic k-file)} for the times that worked.
    With jobs > 1 the missing ones are made by parallel IDL sessions, each in its own
    sub-folder kdir/job<n>/ (IDL and EFIT write fixed-name files in their folder), then copied
    into kdir so that later runs find and reuse them."""
    os.makedirs(kdir, exist_ok=True)
    todo = [t for t in times if not all(os.path.exists(os.path.join(kdir, n)) for n in kfile_names(shot, t))]
    console.start_bar('k-files (IDL)', len(todo))
    if jobs > 1 and len(todo) > 1:
        chunks = [todo[i::jobs] for i in range(min(jobs, len(todo)))]
        info(f'  IDL: making k-files for {len(todo)} times in {len(chunks)} parallel sessions')

        def make(i_chunk):
            i, chunk = i_chunk
            sub_dir = os.path.join(kdir, f'job{i}')
            made = generate_kfiles(shot, chunk, sub_dir, log=lambda m: None, on_done=console.step_bar)
            for base, kin in made.values():
                for path in (base, kin):
                    shutil.copy(path, os.path.join(kdir, os.path.basename(path)))
        with ThreadPoolExecutor(max_workers=len(chunks)) as pool:
            list(pool.map(make, enumerate(chunks)))
    else:
        generate_kfiles(shot, todo, kdir, on_done=console.step_bar)
    console.end_bar()
    # nothing left to make: this checks every k-file
    done = [t for t in times if all(os.path.exists(os.path.join(kdir, n)) for n in kfile_names(shot, t))]
    return generate_kfiles(shot, done, kdir)


if __name__ == '__main__':
    main()
