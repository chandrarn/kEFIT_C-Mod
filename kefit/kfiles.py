"""Step 1: generate the EFIT k-files with the (local, safety-patched) IDL code.

IDL `run_kefit` (kefit/idl/run_kefit.pro) calls the local copy of run_efitkts.pro, which
  - runs EFIT in mode -5 to write the base k-file k<shot>.<ms> with the settings of the
    magnetics-only EFIT21 tree (READS the tree only), and
  - adds the Thomson pressure profile (get_ts_pressure) to make the kinetic k-file
    qx<shot>.<ms>, here with /realr (RPRESS = R of each TS point, EFIT maps it to psi).
This is k-file generation ONLY: the local IDL copies have every tree-writing path
disabled (/RUNEFIT and EFIT mode 2 refused, MDSOUT forced to 0), and every k-file is
checked by kefit.checker before use.
"""
import os
import glob
import subprocess
import time

from . import config
from .console import always, info
from .namelist import check


def ms_of(t):
    """Time in s -> integer ms used in EFIT file names (k1140701023.01800)."""
    return int(round(t * 1000))


def kfile_names(shot, t):
    """(base k-file, kinetic k-file) names that IDL writes for this time."""
    ms = ms_of(t)
    return f'k{shot}.{ms:05d}', f'qx{shot}.{ms:05d}'


# IDL uses a shared (network) license, which is now and then refused for a moment
LICENSE_TRIES = 10
LICENSE_WAIT = 15              # s between tries


def run_idl(script, log_path, env):
    """Run an IDL batch script, console output to log_path. Tries again if IDL got no license."""
    for attempt in range(1, LICENSE_TRIES + 1):
        with open(log_path, 'w') as fh:
            subprocess.run(['idl'], input=script, text=True, stdout=fh, stderr=subprocess.STDOUT,
                           timeout=1800, env=env)
        with open(log_path, errors='replace') as fh:
            if 'Failed to acquire license' not in fh.read():
                return
        if attempt < LICENSE_TRIES:
            always(f'  IDL: no license available (try {attempt} of {LICENSE_TRIES}); '
                   f'trying again in {LICENSE_WAIT} s')
            time.sleep(LICENSE_WAIT)
    raise RuntimeError(f'IDL could not get a license in {LICENSE_TRIES} tries (see {log_path}). Run the same '
                       'command again later, perhaps with fewer --jobs; finished k-files are reused')


def generate_kfiles(shot, times, workdir, log=info, on_done=lambda: None):
    """Run IDL for this shot, ONE CALL PER TIME, and return {t: (base k-file, kinetic k-file)}
    for the times that worked (see why_missing for the others).
    Existing, checked k-files are reused. on_done() is called after each time (progress bar).

    One time per call matters: get_ts_pressure median-filters the core Te and ne over
    (requested times x channels) with a 3x3 window whenever 3 or more times are requested
    in one call, which mixes each middle time's profile with its neighbours (and, on
    shots with alternating TS laser calibrations, mixes the two calibrations)."""
    os.makedirs(workdir, exist_ok=True)
    # IDL batch file that compiles the local routines: the template with the installed path
    setup = os.path.join(workdir, 'setup_kefit.pro')
    with open(os.path.join(config.IDL_DIR, 'setup_kefit.pro')) as fh:
        text = fh.read().replace('{KEFIT_IDL_DIR}', config.IDL_DIR).replace('{WOLFE_DIR}', config.wolfe_dir())
    with open(setup, 'w') as fh:
        fh.write(text)
    # EFIT (spawned by IDL in mode -5) needs the libgfortran.so.4 shipped in kefit/lib
    env = dict(os.environ, LD_LIBRARY_PATH=config.LIB_DIR + ':' + os.environ.get('LD_LIBRARY_PATH', ''))
    out = {t: tuple(os.path.join(workdir, n) for n in kfile_names(shot, t)) for t in times}
    knots = '[' + ','.join(f'{k:g}' for k in config.PP_KNOTS) + ']'
    for t in times:
        if all(os.path.exists(p) for p in out[t]):
            on_done()
            continue
        # IDL batch input: compile the local routines, make the k-files, quit
        script = (f'@{setup[:-4]}\n'
                  f"run_kefit, {shot}, [{t:.4f}], rundir='{workdir}', /realr, ppknti={knots}\n"
                  'exit\n')
        log(f'  IDL: generating k-files for {shot} at {t:.4f} s (k-file generation only)')
        run_idl(script, os.path.join(workdir, f'idl_console_{ms_of(t):05d}.log'), env)
        on_done()
    made = {t: paths for t, paths in out.items() if all(os.path.exists(p) for p in paths)}
    for base, kin in made.values():
        for path, kinetic in [(base, False), (kin, True)]:
            problems, _ = check(path, require_kinetic=kinetic)
            if problems:                          # a safety problem: never go on with such a file
                raise RuntimeError(f'k-file check failed for {path}: {problems}')
    return made


def why_missing(shot, t, kdir):
    """Reason why IDL made no k-files for this time, from its console log (the newest one, in kdir
    or kdir/job<n>/)."""
    name = f'idl_console_{ms_of(t):05d}.log'
    logs = glob.glob(os.path.join(kdir, name)) + glob.glob(os.path.join(kdir, 'job*', name))
    if not logs:
        return 'IDL made no k-file'
    path = max(logs, key=os.path.getmtime)
    with open(path, errors='replace') as fh:
        if 'No valid core TS data' in fh.read():
            return 'no valid core Thomson data'
    return f'IDL made no k-file (see {path})'
