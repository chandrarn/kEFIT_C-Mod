"""Running EFIT (mode 2, from a k-file) with no possibility of writing to MDS+, and
reading its outputs.

Safety layers, all required for every run:
  1. the run copy of the k-file gets MDSGREEN=0 and TABLE_DIR="green/" (a symlink in the run
     folder to kefit/green_local, kept short because EFIT reads it as a Fortran string), so
     EFIT reads Green tables and geometry from files instead of MDS+;
  2. kefit.checker.check() must pass on the run copy (every MDSOUT = 0, no namelist
     text hidden in strings, MDSGREEN = 0, ...);
  3. EFIT runs inside a network namespace with no network at all: the first of
     `unshare -rn`, `unshare -Un`, `bwrap --unshare-net` that works on this machine (some
     machines restrict user namespaces, e.g. Ubuntu 26.04's AppArmor setting blocks
     `unshare -r`). Each candidate is verified before use; with none, nothing runs.
"""
import os
import re
import shutil
import socket
import subprocess

import numpy as np
from scipy.interpolate import RectBivariateSpline
from freeqdsk import geqdsk

from . import config
from .namelist import namelist_block, check, add_entries

# names of the first 24 a-file scalars, in file order (EFIT's a-file format)
A_NAMES = ['tsaisq', 'rcencm', 'bcentr', 'pasmat', 'cpasma', 'rout', 'zout', 'aout',
           'eout', 'doutu', 'doutl', 'vout', 'rcurrt', 'zcurrt', 'qsta', 'betat',
           'betap', 'ali', 'oleft', 'oright', 'otop', 'obott', 'qpsib', 'vertn']


# ways to run a program with no network, in order of preference (none needs root)
ISOLATION_CANDIDATES = [
    ['unshare', '-rn'],                                   # user + network namespace, mapped to root
    ['unshare', '-Un'],                                   # the same without the uid mapping
    ['bwrap', '--unshare-net', '--dev-bind', '/', '/'],   # bubblewrap, whole filesystem visible
]
MDS_HOST = 'alcdata.psfc.mit.edu'
_isolation = None                                         # cached choice (list) once verified


def _isolation_works(prefix):
    """True if, under `prefix`, a TCP connection to the MDS+ server fails both by name and by
    IP address, and a file can still be written (EFIT writes its outputs)."""
    import tempfile
    try:
        ip = socket.gethostbyname(MDS_HOST)               # resolved outside, so the IP test is real
    except OSError:
        ip = None
    targets = [MDS_HOST] + ([ip] if ip else [])
    probe = ('import socket, sys\n'
             f'for host in {targets!r}:\n'
             '    try:\n'
             '        socket.create_connection((host, 8000), timeout=5); print("CONNECTED"); sys.exit()\n'
             '    except OSError:\n'
             '        pass\n'
             'open(sys.argv[1], "w").write("ok")\n'
             'print("blocked")\n')
    with tempfile.TemporaryDirectory() as d:
        test_file = os.path.join(d, 'write_test')
        try:
            out = subprocess.run(prefix + ['python3', '-c', probe, test_file],
                                 capture_output=True, text=True, timeout=60).stdout.strip()
        except (OSError, subprocess.TimeoutExpired):
            return False
        return out == 'blocked' and os.path.exists(test_file)


def isolation_command():
    """The command prefix used to run EFIT without network (verified), or None if no candidate
    works on this machine."""
    global _isolation
    if _isolation is None:
        for prefix in ISOLATION_CANDIDATES:
            if shutil.which(prefix[0]) and _isolation_works(prefix):
                _isolation = prefix
                break
    return _isolation


def network_is_isolated():
    """True if EFIT can be run with no network on this machine (see isolation_command)."""
    return isolation_command() is not None


def prepare_run(src_kfile, rundir, in1=None, inwant=None, kinetic=True):
    """Copy a k-file into `rundir` with the offline settings and the extra IN1/INWANT
    entries, and run the safety checker. Returns the k-file name."""
    os.makedirs(rundir, exist_ok=True)
    name = os.path.basename(src_kfile)
    dst = os.path.join(rundir, name)
    shutil.copy(src_kfile, dst)
    link = os.path.join(rundir, 'green')
    if not os.path.islink(link):
        os.symlink(config.GREEN_DIR, link)
    add_entries(dst, 'IN1', {'MDSGREEN': '0', 'TABLE_DIR': '"green/"', 'IOUT': '1'})
    if in1:
        add_entries(dst, 'IN1', in1)
    if inwant:
        add_entries(dst, 'INWANT', inwant)
    problems, _ = check(dst, require_kinetic=kinetic, require_offline=True)
    if problems:
        raise RuntimeError(f'safety/consistency check failed for {dst}: {problems}')
    return name


def run_efit(rundir, kfile_name):
    """EFIT mode 2 on one k-file, offline. Returns the g-file path (or None).
    The answers piped to EFIT's prompts are: mode 2 (from k-files), 1 file, its name."""
    env = dict(os.environ, LD_LIBRARY_PATH=config.LIB_DIR + ':' + os.environ.get('LD_LIBRARY_PATH', ''))
    with open(os.path.join(rundir, 'logfile'), 'w') as log, open(os.path.join(rundir, 'errfile'), 'w') as err:
        prefix = isolation_command()
        if prefix is None:                         # never run EFIT with network access
            raise RuntimeError('no way to run EFIT without network on this machine (see isolation_command)')
        subprocess.run(prefix + [config.EFIT_EXE], input=f'2\n1\n{kfile_name}\n', text=True,
                       stdout=log, stderr=err, cwd=rundir, env=env, timeout=600)
    # k1140701023.01800 / qx1140701023.01800 -> g1140701023.01800 (lstrip removes the prefix letters)
    g = os.path.join(rundir, 'g' + kfile_name.lstrip('kqx'))
    return g if os.path.exists(g) else None


def efit_flags(rundir):
    """EFIT's own error flags ('Error #n ...') from the run log."""
    text = ''.join(open(os.path.join(rundir, f)).read() for f in ('logfile', 'errfile')
                   if os.path.exists(os.path.join(rundir, f)))
    return sorted(set(m.strip() for m in re.findall(r'Error #\s*\d+[^,\n]*', text)))


###############################################################################
# Output readers
###############################################################################
def afile_of(gfile):
    """The a-file next to an EFIT g-file (g1140701023.01800 -> a1140701023.01800)."""
    return os.path.join(os.path.dirname(gfile), 'a' + os.path.basename(gfile)[1:])


def products(summary_path):
    """g- and a-files of the kinetic and magnetics-only fits of one time, from the run folder that
    summary_<tag>.json belongs to: {'kin_g', 'kin_a', 'mag_g', 'mag_a'}. Outputs written before the
    magnetics-only files were copied to output/ fall back to the run folders in work/ (as
    recorded in the summary), if those still exist."""
    import json
    folder = config.run_folder(summary_path)
    if os.path.basename(os.path.dirname(summary_path)) == 'logs':      # else: old flat layout
        folder = os.path.join(folder, 'eqdsk')
    tag = os.path.basename(summary_path)[len('summary_'):-len('.json')]
    out = {'kin_g': os.path.join(folder, f'gEQDSK_kEFIT_{tag}'), 'kin_a': os.path.join(folder, f'aEQDSK_kEFIT_{tag}'),
           'mag_g': os.path.join(folder, f'gEQDSK_mag_{tag}'), 'mag_a': os.path.join(folder, f'aEQDSK_mag_{tag}')}
    if not all(os.path.exists(p) for p in out.values()):
        js = json.load(open(summary_path))
        work = {'kin_g': js['final']['gfile'], 'kin_a': afile_of(js['final']['gfile']),
                'mag_g': js['mag_gfile'], 'mag_a': afile_of(js['mag_gfile'])}
        for k, p in out.items():
            if not os.path.exists(p):
                if not os.path.exists(work[k]):
                    raise FileNotFoundError(f'{os.path.basename(p)} is not in {folder}, and the run folder '
                                            f'{os.path.dirname(work[k])} no longer exists')
                out[k] = work[k]
    return out


def read_gfile(path):
    """g-file -> dict with the grid, psi_N(R,Z), boundary, and 1-D profiles."""
    with open(path) as fh:
        g = geqdsk.read(fh)
    # g.psi is the poloidal flux per radian [Wb/rad]; psi_N = 0 on the axis, 1 on the boundary
    r = g.rleft + np.linspace(0, g.rdim, g.nx)
    z = g.zmid - g.zdim / 2 + np.linspace(0, g.zdim, g.ny)
    psi = np.asarray(g.psi).T                                    # freeqdsk psi[r, z] -> [z, r]
    return {'r': r, 'z': z, 'psin_grid': (psi - g.simagx) / (g.sibdry - g.simagx),
            'simag': g.simagx, 'sibdry': g.sibdry, 'rmag': g.rmagx, 'zmag': g.zmagx,
            'rbdry': g.rbdry, 'zbdry': g.zbdry, 'rlim': g.rlim, 'zlim': g.zlim,
            'psin': np.linspace(0, 1, g.nx), 'q': np.asarray(g.qpsi), 'pres': np.asarray(g.pres),
            'pprime': np.asarray(g.pprime), 'ffprime': np.asarray(g.ffprime)}


def li3(path):
    """Internal inductance li(3) (ITER definition) of a g-file:
        li(3) = 2 * integral(Bp^2 dV) / (mu0^2 Ip^2 R0),   R0 = (R_max + R_min) / 2 of the LCFS,
    with Bp = |grad psi| / R from the g-file flux, integrated over the inside of the LCFS on a
    fine grid. Checked: li(1) from the same integral matches EFIT's a-file 'ali' to < 1 %."""
    from matplotlib.path import Path
    with open(path) as fh:
        g = geqdsk.read(fh)
    r = g.rleft + np.linspace(0, g.rdim, g.nx)
    z = g.zmid - g.zdim / 2 + np.linspace(0, g.zdim, g.ny)
    spl = RectBivariateSpline(r, z, np.asarray(g.psi))            # psi[r, z] in Wb/rad
    rb, zb = np.asarray(g.rbdry), np.asarray(g.zbdry)
    R = np.linspace(rb.min(), rb.max(), 600)
    Z = np.linspace(zb.min(), zb.max(), 900)
    RR, ZZ = np.meshgrid(R, Z, indexing='ij')
    inside = Path(np.c_[rb, zb]).contains_points(np.c_[RR.ravel(), ZZ.ravel()]).reshape(RR.shape)
    bp2 = (spl(R, Z, dx=1) ** 2 + spl(R, Z, dy=1) ** 2) / RR ** 2
    int_bp2 = np.sum(bp2 * inside * 2 * np.pi * RR) * (R[1] - R[0]) * (Z[1] - Z[0])
    mu0 = 4e-7 * np.pi
    return float(2 * int_bp2 / (mu0 ** 2 * g.cpasma ** 2 * 0.5 * (rb.max() + rb.min())))


def psin_at(eq, r, z):
    """psi_N at points (r, z) (bicubic spline of the g-file flux)."""
    return RectBivariateSpline(eq['z'], eq['r'], eq['psin_grid'])(np.atleast_1d(z), np.atleast_1d(r), grid=False)


def read_afile(path):
    """First 24 scalars of the a-file (chi2, Ip, shape, betap, li, ...)."""
    numbers = []
    with open(path) as fh:
        lines = fh.readlines()
    for line in lines[4:10]:      # 4 header records, then 6 records of 4 numbers (1x,4e16.9)
        numbers += [float(x) for x in re.findall(r'[-+]?\d*\.\d+[EeDd][-+]\d+', line)]
    return dict(zip(A_NAMES, numbers))


def read_fitout_pressure(path):
    """Total and per-point pressure chi^2 that EFIT computed (last block of fitout.dat)."""
    lines = open(path).read().splitlines()
    starts = [i for i, line in enumerate(lines) if 'chi pressure' in line]
    if not starts:
        return np.nan, None
    i = starts[-1]
    vals = []
    for line in lines[i + 2:]:
        nums = re.findall(r'[-+]?\d*\.\d+[Ee][-+]\d+', line)
        if not nums or len(nums) != len(line.split()):
            break
        vals += [float(x) for x in nums]
    return float(lines[i + 1]), np.array(vals)
