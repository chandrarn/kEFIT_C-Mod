"""
kEFIT: paths and default fit settings.

Two kinds of paths:
  * files shipped with the package (IDL routines, the libgfortran copy for the EFIT binary,
    the local Green-table directory): found next to this file, wherever kefit is installed;
  * everything the pipeline WRITES (MDS+ caches, tree backups, k-files and EFIT runs, final
    products): under one base directory, chosen with --base-dir, or the environment variable
    KEFIT_BASE_DIR, or else the current working directory. See set_base_dir().
"""
import os
import glob

# ----------------------------------------------------------------------------- package files
PACKAGE_DIR = os.path.dirname(os.path.abspath(__file__))
IDL_DIR = os.path.join(PACKAGE_DIR, 'idl')                  # local, safety-patched IDL routines
LIB_DIR = os.path.join(PACKAGE_DIR, 'lib')                  # libgfortran.so.4 for the EFIT binary
GREEN_DIR = os.path.join(PACKAGE_DIR, 'green_local') + '/'  # Green tables + fixed dprobe.dat
EFIT_EXE = '/usr/local/cmod/codes/efit/bin/efitd6565d'      # 65x65, double precision (system)
# J. Wolfe's original IDL routines used by run_efitkts (get_ts_pressure, ...). Home folders are
# mounted at /mnt/home on some C-Mod machines and at /home on others: the first folder that
# holds the routines is used. Override with the environment variable KEFIT_WOLFE_DIR.
WOLFE_DIR_CANDIDATES = ['/mnt/home/wolfe', '/home/wolfe']


def wolfe_dir():
    """Folder with the original run_efitkts routines on this machine (see WOLFE_DIR_CANDIDATES)."""
    marker = os.path.join('idl', 'run_efit', 'get_ts_pressure.pro')
    for d in ([os.environ['KEFIT_WOLFE_DIR']] if os.environ.get('KEFIT_WOLFE_DIR') else []) + WOLFE_DIR_CANDIDATES:
        if os.path.exists(os.path.join(d, marker)):
            return d
    raise RuntimeError('the original run_efitkts IDL routines (idl/run_efit/get_ts_pressure.pro) were not '
                       f'found under {WOLFE_DIR_CANDIDATES}; set KEFIT_WOLFE_DIR to the folder holding them')

# ----------------------------------------------------------------------------- output folders
def set_base_dir(base=None):
    """Set the folder everything is written under (default: $KEFIT_BASE_DIR, else the current
    working directory):
        data/    MDS+ fetch caches (Thomson, ECE), safe to delete
        backup/  read-only copies of the EFIT21/EFIT01 trees of each shot (MDS+ safety check)
        work/    k-files and every EFIT run (iterations), per shot
        output/  final products (g/a/k-files, figures, summaries), per shot
    """
    global BASE_DIR, DATA_DIR, BACKUP_DIR, WORK_DIR, OUTPUT_DIR
    BASE_DIR = os.path.abspath(base or os.environ.get('KEFIT_BASE_DIR') or os.getcwd())
    DATA_DIR = os.path.join(BASE_DIR, 'data')
    BACKUP_DIR = os.path.join(BASE_DIR, 'backup')
    WORK_DIR = os.path.join(BASE_DIR, 'work')
    OUTPUT_DIR = os.path.join(BASE_DIR, 'output')


set_base_dir()


def analysis_folder(shot, folder, default_sub):
    """Folder read by kefit-timeseries / kefit-sequence, as (path, read subfolders too?).
    folder given: output/<shot>/<folder>, subfolders included.
    folder not given: output/<shot>/<default_sub> if it exists (e.g. runs made with
    --out-subdir timeseries/<part>), else the summaries directly in output/<shot>/ (runs made
    without --out-subdir), without subfolders, so that other runs of the shot kept in
    subfolders are not mixed in."""
    root = os.path.join(OUTPUT_DIR, str(shot))
    if folder is not None:
        return os.path.join(root, folder), True
    if os.path.isdir(os.path.join(root, default_sub)):
        return os.path.join(root, default_sub), True
    return root, False


# Layout of a run folder, output/<shot>/[<subdir>/]:
#   plots/  every figure (.pdf)
#   eqdsk/  g- and a-files (kinetic and magnetics-only), and the k-file of the kinetic fit
#   logs/   summary_<tag>.json, summary.txt, and the number tables of the analysis tools
def out_path(folder, kind, name):
    """Path of output file `name` in the plots/, eqdsk/ or logs/ part of a run folder (created)."""
    assert kind in ('plots', 'eqdsk', 'logs')
    os.makedirs(os.path.join(folder, kind), exist_ok=True)
    return os.path.join(folder, kind, name)


def run_folder(summary_path):
    """The run folder a summary_<tag>.json belongs to. Outputs from before 21 Dec 2026 have all
    their files directly in the run folder, without logs/."""
    folder = os.path.dirname(os.path.abspath(summary_path))
    return os.path.dirname(folder) if os.path.basename(folder) == 'logs' else folder


def find_summaries(folder, shot, recursive=False):
    """Every summary_<shot>_<ms>.json of the runs in folder (and its subfolders if recursive), in
    the present or the old flat layout. A time that a run folder has in both counts once: the
    one in logs/ is the newer."""
    name = f'summary_{shot}_*.json'
    if recursive:
        paths = glob.glob(os.path.join(folder, '**', name), recursive=True)
    else:
        paths = glob.glob(os.path.join(folder, name)) + glob.glob(os.path.join(folder, 'logs', name))
    found = {}
    for path in sorted(paths, key=lambda p: os.path.basename(os.path.dirname(p)) == 'logs'):
        found[run_folder(path), os.path.basename(path)] = path         # logs/ come last and win
    return sorted(found.values())


# ----------------------------------------------------------------------------- EFIT trees
EFIT_TREE = 'efit21'          # magnetics-only EFIT used for settings, TS mapping, comparison

# ----------------------------------------------------------------------------- Thomson
TS_R = 0.69                   # m, major radius of the vertical TS chords
TS_TCI_RANGE = (0.8, 1.2)     # warn if the TS line integral / TCI is outside this
MAX_REL_TE_ERR = 1.0          # drop TS pressure points with sigma_Te/Te above this

# ----------------------------------------------------------------------------- pressure fit
PP_KNOTS = [0.0, 0.25, 0.5, 0.75, 0.9, 1.0]    # p' spline knots (psi_N)
PP_TENSION = 20.0             # spline tension: p' close to piecewise linear, no overshoot
P_BDRY_SIG = 500.0            # Pa, boundary point p(psi_N=1) = 0 +- this
PP_ZERO_ENDS = True           # p'(0) = p'(1) = 0 (KPPBDRY/PPBDRY at the first/last knot)

# ----------------------------------------------------------------------------- q = 1
Q1_WEIGHT = 1.0               # FWTXXQ, weight of q = 1 at the sawtooth inversion radius
TOL_PSI = 0.005               # stop when the inversion-radius psi_N changes by less than this
                              # (EFIT run-to-run jitter is ~0.003-0.006; 0.005 in psi_N is < 1 mm in R)
MAX_IT = 8                    # max EFIT runs per stage
SAWTOOTH_WINDOW = 0.020       # s, crashes averaged for R_inv (or the nearest 3 within 50 ms)

# ----------------------------------------------------------------------------- edge model
EDGE_PSI_M = 0.5              # psi_N beyond which the monotone edge model replaces the TS points
EDGE_ALPHA = (1.5, 10.0)      # allowed range of the model's exponent alpha
EDGE_STEP = 0.05              # spacing of the synthetic edge-model points in psi_N
EDGE_REL_SIG = 0.05           # relative error of the synthetic points (floor P_BDRY_SIG)
TOL_EDGE = 0.03               # stop when the model's p_m and alpha change by less than this
# --edge-model auto, decided for each time: the edge model is tried if the plain kinetic fit's
# p(psi_N) rises by more than EDGE_AUTO_RISE anywhere, and kept only if it still describes the TS
# points it replaces (chi2 per point up to EDGE_MAX_CHI2, i.e. about 2 sigma). It cannot make a
# pedestal: at flat-top it gave chi2 5-33 per point in the runs of Dec 2026, against 1-4 in
# low-pressure edges. A plain fit with p below EDGE_NEG_P is unphysical, and always replaced.
EDGE_AUTO_RISE = 1.0          # kPa
EDGE_MAX_CHI2 = 4.0
EDGE_NEG_P = -1.0             # kPa
