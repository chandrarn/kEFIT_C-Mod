"""Sawtooth inversion radius from ECE (GPC + GPC2), read-only. See docs/WORKFLOW.md.

  1. Crashes: sudden drops of Te on the GPC channel nearest the magnetic axis at each time
     (the ECE resonances move inward as B_t is ramped down, so the channel changes):
     d = <Te>(0.05..0.25 ms after) - <Te>(0.25..0.05 ms before) below -6x the local noise
     and below -1.5 %, at least 0.6 ms apart.
  2. Inversion radius at time t: dTe/Te across each crash on the low-field-side channels of
     GPC and GPC2, averaged over the crashes within +-20 ms (or the nearest 3 within 50 ms),
     first negative -> positive zero crossing going outward. ECE views are horizontal, so
     R_inv is at Z = 0. Channel radii: the stored radii (computed for EFIT times), extended
     past their last time with R ~ B_t (2nd harmonic at fixed frequency).
FRCECE is not used (noise-dominated on these shots); soft x-ray agrees with ECE to ~1 cm
outside the ICRF-heated phases but is not a Te proxy during them.
"""
import os
import numpy as np
import MDSplus

from .mds import connect
from . import config

GPC = r'\CMOD::TOP.ELECTRONS:ECE.GPC_RESULTS:'
GPC2 = r'\CMOD::TOP.ELECTRONS:GPC_2:RESULTS:'
MIN_TE = 0.15                 # keV, ignore ECE channels below this


def fetch(shot):
    """GPC/GPC2 Te and radii, B_t and Ip; cached in data/sawtooth_<shot>.npz."""
    cache = os.path.join(config.DATA_DIR, f'sawtooth_{shot}.npz')
    if os.path.exists(cache):
        return dict(np.load(cache))
    conn = connect()
    get = lambda expr: np.asarray(conn.get(expr).data())
    d = {}
    conn.openTree('magnetics', shot)
    d['ip'], d['t_ip'] = get(r'\magnetics::ip'), get(r'dim_of(\magnetics::ip)')
    d['bt'], d['t_bt'] = get(r'\magnetics::btor'), get(r'dim_of(\magnetics::btor)')
    conn.closeAllTrees()
    conn.openTree('cmod', shot)
    d['gpc'] = np.array([get(f'{GPC}TE:TE{i}') for i in range(1, 10)])
    d['t_gpc'] = get(f'dim_of({GPC}TE:TE1)')
    d['gpc_R'] = np.array([get(f'{GPC}RAD:R{i}') for i in range(1, 10)])
    d['t_gpc_R'] = get(f'dim_of({GPC}RAD:R1)')
    d['gpc2'] = get(f'{GPC2}GPC2_TE')
    d['t_gpc2'] = get(f'dim_of({GPC2}GPC2_TE0)')
    d['gpc2_R'] = get(f'{GPC2}RADII')            # same (EFIT) timebase as the GPC radii
    conn.closeAllTrees()
    os.makedirs(config.DATA_DIR, exist_ok=True)
    np.savez_compressed(cache, **d)
    return d


def channel_radii(d, name, t):
    """ECE channel radii [m] at time t (see module docstring)."""
    R, tR = d[f'{name}_R'], d['t_gpc_R']
    if t <= tR[-1]:
        return np.array([np.interp(t, tR, R[i]) for i in range(R.shape[0])])
    return R[:, -1] * np.interp(t, d['t_bt'], d['bt']) / np.interp(tR[-1], d['t_bt'], d['bt'])


def _running_mean(y, k):
    """Mean of y[i:i+k] at index i (forward-looking window); nan for the last k-1 samples."""
    c = np.concatenate([[0.0], np.cumsum(y)])
    out = np.full(len(y), np.nan)
    out[:len(y) - k + 1] = (c[k:] - c[:-k]) / k
    return out


def detect_crashes(d, r_axis_of_t, t_start=0.3):
    """Crash times [s] on the GPC channel nearest the axis (r_axis_of_t: t -> R_axis [m])."""
    t, te = d['t_gpc'], d['gpc']
    ip_on = d['t_ip'][np.abs(d['ip']) > 100e3]
    t_stop = ip_on[-1] if len(ip_on) else t[-1]          # ignore everything after |Ip| < 100 kA
    dt = np.median(np.diff(t))
    k_gap, k_avg = max(1, round(0.05e-3 / dt)), max(1, round(0.20e-3 / dt))
    n = len(t)
    rel = np.full(te.shape, np.nan)       # relative step in Te at each sample, per channel
    noise = np.full(te.shape, np.nan)     # robust noise level of `rel` in 50 ms blocks
    block = round(0.05 / dt)
    for ch in range(te.shape[0]):
        # mean over 0.2 ms starting 0.05 ms after the sample, minus the same before it,
        # relative to the local Te level (201-sample centred mean)
        m = _running_mean(te[ch], k_avg)
        after, before = np.roll(m, -k_gap), np.roll(m, k_gap + k_avg)
        level = np.roll(_running_mean(te[ch], 201), 100)
        rel[ch] = (after - before) / np.where(level > MIN_TE, level, np.nan)
        for s in range(0, n, block):
            seg = rel[ch, s:s + block]
            seg = seg[np.isfinite(seg)]
            if len(seg) > 10:     # 1.4826 x median absolute deviation = sigma for Gaussian noise
                noise[ch, s:s + block] = 1.4826 * np.median(abs(seg - np.median(seg)))
    # in every 10 ms block, use the GPC channel closest to the magnetic axis
    use = np.zeros(n, int)
    step = round(0.01 / dt)
    for s in range(0, n, step):
        tt = t[min(s + step // 2, n - 1)]
        use[s:s + step] = int(np.argmin(abs(channel_radii(d, 'gpc', tt) - r_axis_of_t(tt))))
    idx = np.arange(n)
    r, sig = rel[use, idx], noise[use, idx]
    # candidate samples: a drop of more than 6 sigma and more than 1.5 %
    cand = np.where((r < -6 * sig) & (r < -0.015) & (t > t_start) & (t < t_stop))[0]
    # keep only the deepest sample within +-0.6 ms, and crashes at least 0.6 ms apart
    crashes, min_sep = [], round(0.6e-3 / dt)
    for i in cand:
        lo, hi = max(0, i - min_sep), min(n, i + min_sep)
        if r[i] == np.nanmin(r[lo:hi]) and (not crashes or i - crashes[-1] >= min_sep):
            crashes.append(i)
    return t[np.array(crashes, int)]


def _window_mean(t, y, t0, t1):
    """Time average of y (last axis = time) over t0 <= t <= t1."""
    m = (t >= t0) & (t <= t1)
    return y[..., m].mean(axis=-1)


def crash_profile(d, tc, r_axis):
    """(R, dTe/Te) on the usable low-field-side ECE channels across the crash at tc."""
    R_all, dte_all = [], []
    # Te is averaged in a short window before and after the crash (s, relative to tc); GPC2 is
    # sampled 5x slower than GPC, so its windows are longer and kept further from the crash
    for name, pre, post in [('gpc', (-0.45e-3, -0.10e-3), (0.10e-3, 0.45e-3)),
                            ('gpc2', (-0.80e-3, -0.20e-3), (0.20e-3, 0.80e-3))]:
        t, te = d[f't_{name}'], d[name]
        R = channel_radii(d, name, tc)
        before = _window_mean(t, te, tc + pre[0], tc + pre[1])
        after = _window_mean(t, te, tc + post[0], tc + post[1])
        ok = (before > MIN_TE) & (R > r_axis)
        R_all += list(R[ok])
        with np.errstate(all='ignore'):
            dte_all += list(((after - before) / before)[ok])
    order = np.argsort(R_all)
    return np.array(R_all)[order], np.array(dte_all)[order]


def inversion_radius(crash_t, d, t0, r_axis):
    """(R_inv [m] at Z=0, number of crashes used) at time t0; (nan, n) if none is found.
    The dTe/Te profiles of the selected crashes are put on a common 6 mm grid from the axis
    outward, averaged, and R_inv is the first negative -> positive zero crossing."""
    sel = crash_t[abs(crash_t - t0) <= config.SAWTOOTH_WINDOW]
    if len(sel) < 3:
        near = crash_t[np.argsort(abs(crash_t - t0))[:3]]
        sel = near[abs(near - t0) <= 0.05]
    if len(sel) == 0:
        return np.nan, 0
    grid = np.arange(r_axis, r_axis + 0.20, 0.006)
    stack = []
    for tc in sel:
        R, dte = crash_profile(d, tc, r_axis)
        if len(R) >= 3:
            stack.append(np.interp(grid, R, dte, left=np.nan, right=np.nan))
    if not stack:
        return np.nan, 0
    with np.errstate(all='ignore'):
        prof = np.nanmean(stack, axis=0)
    for i in range(len(grid) - 1):
        if prof[i] < 0 <= prof[i + 1]:
            return grid[i] + (grid[i + 1] - grid[i]) * (-prof[i]) / (prof[i + 1] - prof[i]), len(stack)
    return np.nan, len(stack)
