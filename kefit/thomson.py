"""Thomson-scattering frame check against the interferometer (read-only).

On these shots alternate TS frames can disagree with the TCI line-integrated density
(1140701023: odd frames TS/TCI ~ 0.95, even frames ~ 0.6). For every
requested time this integrates the TS density of the frame get_ts_pressure will use along
the vertical TS chord and compares it with the nearest TCI chord. The pipeline warns if
the ratio is outside config.TS_TCI_RANGE; pick a neighbouring frame (TS is 100 Hz) then.
"""
import os
import numpy as np
import MDSplus

from .mds import connect
from . import config

E_CHARGE = 1.6022e-19


def fetch(shot):
    """Core + edge TS, TCI and the EFIT rmid table; cached in data/ts_<shot>.npz."""
    cache = os.path.join(config.DATA_DIR, f'ts_{shot}.npz')
    if os.path.exists(cache):
        return dict(np.load(cache))
    conn = connect()
    get = lambda expr: np.asarray(conn.get(expr).data(), dtype=float)
    d = {}
    conn.openTree('magnetics', shot)
    d['ip'], d['ip_t'] = get(r'\magnetics::ip'), get(r'dim_of(\magnetics::ip)')
    conn.closeAllTrees()
    conn.openTree('electrons', shot)
    core = r'\yag_new.results.profiles:'
    d['core_te'] = get(core + 'te_rz') * 1e3
    d['core_ne'] = get(core + 'ne_rz')
    d['core_rmid'] = get(core + 'r_mid_t')
    d['core_z'] = get(r'dim_of(\yag_new.results.profiles:te_rz,1)')
    d['ts_time'] = get(r'.yag.results.details:timebase')
    d['edge_te'] = get(r'.yag_edgets.results:te')
    d['edge_ne'] = get(r'.yag_edgets.results:ne')
    d['edge_rmid'] = get(r'.yag_edgets.results:rmid')
    d['edge_z'] = get(r'.yag_edgets.data:fiber_z')
    tci_r = get(r'\ELECTRONS::TOP.TCI.RESULTS:RAD')
    ich = int(np.argmin(abs(tci_r - config.TS_R)))
    node = rf'\ELECTRONS::TOP.TCI.RESULTS:NL_{ich + 1:02d}'
    d['tci_nl'], d['tci_t'], d['tci_r'] = get(node), get(f'dim_of({node})'), tci_r[ich]
    conn.closeAllTrees()
    conn.openTree(config.EFIT_TREE, shot)
    d['efit_rmid'] = get(r'\efit_rmid')
    d['efit_t'] = get(r'dim_of(\efit_aeqdsk:cpasma)')
    conn.closeAllTrees()
    os.makedirs(config.DATA_DIR, exist_ok=True)
    np.savez(cache, **d)
    return d


def ts_tci_ratio(d, t, e21):
    """(TS frame index, frame time, TS/TCI line-integral ratio) for the frame nearest t.
    `e21` is an eqtools EFIT21 object used for psi_N along the chord."""
    it = int(np.argmin(abs(d['ts_time'] - t)))
    # core + edge TS profile of this frame, against R_mid (outboard midplane radius)
    te = np.concatenate([d['core_te'][:, it], d['edge_te'][:, it]])
    ne = np.concatenate([d['core_ne'][:, it], d['edge_ne'][:, it]])
    rmid = np.concatenate([d['core_rmid'][:, it], d['edge_rmid'][:, it]])
    ok = (te > 0) & (ne > 0) & (rmid > 0) & np.isfinite(te) & np.isfinite(ne)
    if ok.sum() < 3:
        return it, d['ts_time'][it], np.nan
    # R_mid -> psi_N with EFIT21's rmid table (R_mid on a uniform psi_N grid)
    ie = int(np.argmin(abs(d['efit_t'] - d['ts_time'][it])))
    grid = d['efit_rmid'][:, ie]
    psin_pts = np.interp(rmid[ok], grid, np.linspace(0, 1, len(grid)), right=1.0)
    order = np.argsort(psin_pts)
    # integrate n_e(psi_N) along the vertical chord at R = TS_R (zero outside the LCFS),
    # and divide by the interferometer line integral at the same time
    z = np.linspace(-0.45, 0.45, 361)
    with np.errstate(all='ignore'):
        psin_chord = e21.rz2psinorm(np.full(len(z), config.TS_R), z, d['ts_time'][it])
    ne_chord = np.where(psin_chord <= 1, np.interp(psin_chord, psin_pts[order], ne[ok][order]), 0.0)
    ratio = np.trapezoid(ne_chord, z) / np.interp(d['ts_time'][it], d['tci_t'], d['tci_nl'])
    return it, d['ts_time'][it], ratio


def agreeing_frame(d, t, e21, tci_range, max_frames=2):
    """Option --ts-frames agree: the TS frame nearest to t (within +-max_frames frames) whose
    TS/TCI ratio lies in tci_range. Returns (frame time, ratio), or (None, ratio of the
    nearest frame) if no frame nearby agrees."""
    it0 = int(np.argmin(abs(d['ts_time'] - t)))
    order = sorted(range(max(0, it0 - max_frames), min(len(d['ts_time']), it0 + max_frames + 1)),
                   key=lambda i: abs(d['ts_time'][i] - t))
    for i in order:
        ratio = ts_tci_ratio(d, d['ts_time'][i], e21)[2]
        if tci_range[0] <= ratio <= tci_range[1]:
            return float(d['ts_time'][i]), ratio
    return None, ts_tci_ratio(d, t, e21)[2]


def scale_kfile_to_tci(src, dst_dir, ratio):
    """Option --ts-scale-tci: copy the kinetic k-file to dst_dir and append PRESSR and SIGPRE of
    the TS points multiplied by 1/ratio (= TCI/TS), i.e. the TS density rescaled to the
    interferometer line integral (p is proportional to n_e at fixed T_e). Returns the new path.
    The file name is kept, because EFIT derives its output names from it."""
    import shutil
    from .namelist import read_namelist, add_entries, fmt
    os.makedirs(dst_dir, exist_ok=True)
    dst = os.path.join(dst_dir, os.path.basename(src))
    shutil.copy(src, dst)
    in1 = read_namelist(open(dst).read(), 'IN1')
    n = in1['npress']
    f = 1.0 / ratio
    add_entries(dst, 'IN1', {'PRESSR': fmt(np.array(in1['pressr'][:n], float) * f),
                             'SIGPRE': fmt(np.array(in1['sigpre'][:n], float) * f)})
    return dst
