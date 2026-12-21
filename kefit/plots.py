"""Step 5 figures: the presentation figure final_<shot>_<ms>.pdf, and sawtooth_check_*.pdf,
the visual check of the ECE inversion radius used for q = 1 (bottom of this file).

Panels: flux surfaces (EFIT21, offline magnetics-only rerun 'mag', kinetic 'kin') with the TS
positions and the ECE inversion radius; q; pressure with the data as fitted; p'; and the
toroidal current density along Z = 0.
"""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from . import config
from .efit import psin_at
from .namelist import read_namelist

MU0 = 4e-7 * np.pi
STYLE = {'EFIT21': dict(color='k', ls='-', lw=1.2),
         'mag':    dict(color='C0', ls='--', lw=1.2),
         'kin':    dict(color='C3', ls='-', lw=1.6)}


def eq_from_efit21(e21, t):
    """EFIT21 slice (eqtools) as the same dict as efit.read_gfile (only what is plotted)."""
    it = int(np.argmin(abs(e21.getTimeBase() - t)))
    tt = e21.getTimeBase()[it]
    r, z = e21.getRGrid(), e21.getZGrid()
    nq = e21.getQProfile().shape[1]
    return {'r': r, 'z': z, 'psin_grid': e21.rz2psinorm(r, z, tt, make_grid=True),
            'rbdry': e21.getRLCFS()[it], 'zbdry': e21.getZLCFS()[it],
            'rlim': e21.getMachineCrossSection()[0], 'zlim': e21.getMachineCrossSection()[1],
            'psin': np.linspace(0, 1, nq), 'q': e21.getQProfile()[it], 'pres': e21.getFluxPres()[it],
            'pprime': e21.getPPrime()[it], 'ffprime': e21.getFFPrime()[it], 'time': tt}


def jphi_midplane(e, sign=1.0):
    """J_phi(R) at Z = 0 from the g-file profiles: R p' + FF'/(mu0 R), zero outside the LCFS."""
    R = np.linspace(e['r'][0], e['r'][-1], 400)
    psin = psin_at(e, R, np.zeros_like(R))
    j = sign * (R * np.interp(psin, e['psin'], e['pprime']) + np.interp(psin, e['psin'], e['ffprime']) / (MU0 * R))
    j[psin > 1.0] = 0.0
    return R, j


def pressure_points(kfile, eq, ts_good):
    """Pressure data of the final k-file, with a mask for each kind of point:
      ts_efit   TS points fitted by EFIT itself
      ts_edge   TS points used only to fit the edge model (weight 0 in EFIT)
      ts_drop   TS points not used (error too large, or outside the LCFS)
      model     points generated from the edge model;  bdry   the boundary point p(1) = 0
    TS points have RPRESS = R > 0 (psi_N from `eq`), the others RPRESS = -psi_N. ts_good =
    kinetic.edge_filter() of the IDL k-file: 1/0 per TS point (they come first in the k-file)."""
    in1 = read_namelist(open(kfile).read(), 'IN1')
    n = in1['npress']
    rp = np.array(in1['rpress'][:n], float)
    zp = np.array(in1['zpress'][:n], float)
    ts = rp > 0
    psin = -rp.copy()
    psin[ts] = psin_at(eq, rp[ts], zp[ts])
    fwt = np.array(in1['fwtpre'][:n], float)
    good = np.zeros(n, bool)
    good[:len(ts_good)] = np.asarray(ts_good) > 0
    model = (~ts) & (rp != -1.0)
    ts_edge = ts & (fwt == 0) & good & (psin < 1.0) & model.any()
    return {'R': rp, 'Z': zp, 'p': np.array(in1['pressr'][:n], float), 'sig': np.array(in1['sigpre'][:n], float),
            'psin': psin, 'ts_efit': ts & (fwt > 0), 'ts_edge': ts_edge,
            'ts_drop': ts & (fwt == 0) & ~ts_edge, 'bdry': (~ts) & (rp == -1.0), 'model': model}


def plot_final(path, shot, ms, eqs, pts, r_inv, p_rf, subtitle, alpha=None):
    """The presentation figure. eqs = {'EFIT21', 'mag', 'kin'} equilibrium dicts; pts from
    pressure_points(); r_inv [m] or nan; p_rf = ICRF power [MW] (title only);
    alpha = exponent of the edge model, if used (legend only)."""
    fig = plt.figure(figsize=(11, 8.5))
    gs = fig.add_gridspec(2, 3, width_ratios=[1.1, 1, 1])
    ax_fs = fig.add_subplot(gs[:, 0])
    ax_q, ax_p = fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[0, 2])
    ax_pp, ax_j = fig.add_subplot(gs[1, 1]), fig.add_subplot(gs[1, 2])

    ax_fs.plot(eqs['kin']['rlim'], eqs['kin']['zlim'], color='0.5', lw=1)
    for name, e in eqs.items():
        ax_fs.contour(e['r'], e['z'], e['psin_grid'], levels=[0.2, 0.4, 0.6, 0.8, 0.95],
                      colors=STYLE[name]['color'], linestyles=STYLE[name]['ls'], linewidths=0.7)
        ax_fs.plot(e['rbdry'], e['zbdry'], **STYLE[name], label=name)
    # same TS markers here and in the pressure panel: (mask, marker style, legend)
    ts_kinds = [(pts['ts_efit'], dict(marker='o', ms=3.5), 'TS (EFIT fit)'),
                (pts['ts_edge'], dict(marker='o', ms=5, mfc='none'), 'TS (edge model fit)'),
                (pts['ts_drop'], dict(marker='x', ms=6), 'TS (not used)')]
    for m, style, label in ts_kinds:
        if m.any():
            ax_fs.plot(pts['R'][m], pts['Z'][m], ls='none', color='g', label=label, **style)
    if np.isfinite(r_inv):
        ax_fs.plot([r_inv], [0.0], '*', ms=12, color='m', label='ECE sawtooth inversion radius')
    ax_fs.set_aspect('equal')
    ax_fs.set_xlim(0.40, 0.95)
    ax_fs.set_ylim(-0.50, 0.50)
    ax_fs.set_xlabel('R [m]')
    ax_fs.set_ylabel('Z [m]')
    ax_fs.legend(fontsize=7, loc='upper right')
    ax_fs.set_title(r'LCFS and $\psi_N$=0.2,0.4,0.6,0.8,0.95', fontsize=9)

    for name, e in eqs.items():
        ax_q.plot(e['psin'], e['q'], **STYLE[name], label=name)
        ax_p.plot(e['psin'], e['pres'] / 1e3, **STYLE[name], label=name)
        ax_pp.plot(e['psin'], e['pprime'] / 1e6, **STYLE[name], label=name)
    # plot J_phi positive whatever the sign convention of the g-file (Ip direction)
    R, j = jphi_midplane(eqs['kin'])
    sign = 1.0 if np.nanmax(j) > -np.nanmin(j) else -1.0
    for name in ('mag', 'kin'):                 # EFIT21's 33x33 grid is too coarse for J_phi
        R, j = jphi_midplane(eqs[name], sign)
        ax_j.plot(R * 100, j / 1e6, **STYLE[name], label=name)
    if np.isfinite(r_inv):
        psi_inv = float(psin_at(eqs['kin'], r_inv, 0.0)[0])
        ax_q.plot([psi_inv], [1.0], '*', ms=12, color='m', label='ECE R$_{inv}$ (q = 1 constraint)')
        ax_j.axvline(r_inv * 100, color='m', lw=0.8, ls=':', label='ECE R$_{inv}$')

    for m, style, label in ts_kinds:
        if m.any():
            # no error bars on unused points: theirs can be larger than the whole panel
            err = None if style['marker'] == 'x' else pts['sig'][m] / 1e3
            ax_p.errorbar(pts['psin'][m], pts['p'][m] / 1e3, yerr=err, ls='none', elinewidth=0.8,
                          color='g', label=label, **style)
    if pts['model'].any():
        m = pts['model']
        # alpha at its limit: the model could not follow the TS points it was fitted to
        at_limit = min(abs(alpha - limit) for limit in config.EDGE_ALPHA) < 0.01
        ax_p.errorbar(pts['psin'][m], pts['p'][m] / 1e3, yerr=pts['sig'][m] / 1e3, fmt='s', ms=3,
                      mfc='none', color='C3', label=rf'edge model ($\alpha$ = {alpha:.1f}' + (', at limit)' if at_limit else ')'))
    b = pts['bdry']
    ax_p.errorbar(pts['psin'][b], pts['p'][b] / 1e3, yerr=pts['sig'][b] / 1e3, fmt='D', ms=4,
                  color='k', label=r'boundary point $p(1)=0$')

    ax_q.set_ylabel('q')
    ax_q.axhline(1, color='0.6', lw=0.5)
    ax_q.set_ylim(0.5, min(8, ax_q.get_ylim()[1]))
    ax_p.set_ylabel('p [kPa]')
    ax_p.set_ylim(bottom=0)
    ax_pp.set_ylabel(r"p' [MPa/(Wb/rad)]")
    ax_j.set_ylabel(r'$J_\phi$ at Z=0 [MA/m$^2$]')
    ax_j.set_xlabel('R [cm]')
    ax_j.set_xlim(40, 95)
    for a in [ax_q, ax_p, ax_pp]:
        a.set_xlabel(r'$\psi_N$')
        a.set_xlim(0, 1.05)
    for a in [ax_q, ax_p, ax_pp, ax_j]:
        a.grid(alpha=0.3)
    ax_q.legend(fontsize=7)
    ax_p.legend(fontsize=6)
    ax_j.legend(fontsize=7)
    fig.suptitle(f'{shot}  t = {ms} ms   (EFIT21 slice {eqs["EFIT21"]["time"]*1e3:.0f} ms;  '
                 f'P_RF = {p_rf:.2f} MW)\n{subtitle}', fontsize=10)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


# ---------------------------------------------------------------------------------------------
# sawtooth_check_<shot>_<ms>-<ms>.pdf: visual check of the ECE inversion radius used for q = 1
# ---------------------------------------------------------------------------------------------

def r_q1_midplane(e):
    """Outboard R [m] at Z = 0 of the (outermost) q = 1 surface of a g-file dict; nan if q > 1."""
    below = np.where(e['q'] < 1)[0]
    if not len(below):
        return np.nan
    psi1 = np.interp(1.0, e['q'][:below[-1] + 2], e['psin'][:below[-1] + 2])
    R = np.linspace(e['rmag'], e['r'][-1], 1000)
    return float(np.interp(psi1, psin_at(e, R, np.zeros_like(R)), R))


def _crashes_near(crash_t, t, window):
    """The crashes inversion_radius uses at time t (same selection rule)."""
    sel = crash_t[abs(crash_t - t) <= window]
    if len(sel) < 3:
        near = crash_t[np.argsort(abs(crash_t - t))[:3]]
        sel = near[abs(near - t) <= 0.05]
    return sel


def plot_sawtooth_check(path, shot, sd, crash_t, tb, rmag, fits, window):
    """Sanity check of the q = 1 constraint.

    fits: list of (t [s], R_inv [m] or nan, R(q=1) of the kinetic fit [m] or nan), one per time.
    Top: dTe/Te of every low-field-side ECE channel across each crash vs (t, R), with R_inv
    every few ms, the EFIT21 axis, R_inv used and the kinetic R(q=1).  Middle: GPC traces just
    inside/outside R_inv around the middle time.  Bottom: dTe/Te vs R at each time.
    """
    from . import sawtooth          # local import: plots.py is otherwise MDS+-free
    r_axis = lambda tt: float(np.interp(tt, tb, rmag))
    fits = sorted(fits)
    fit_t = np.array([f[0] for f in fits])
    fit_rinv = np.array([f[1] for f in fits], float)
    fit_rq1 = np.array([f[2] for f in fits], float)
    t0, t1 = fit_t.min() - 0.05, fit_t.max() + 0.05
    crash_w = crash_t[(crash_t > t0) & (crash_t < t1)]

    n = len(fits)
    ncol = min(n, 4)
    nrow = int(np.ceil(n / ncol))
    fig = plt.figure(figsize=(13, 7.5 + 3.5 * nrow))
    gs = fig.add_gridspec(2 + nrow, ncol, height_ratios=[1.4, 1] + [1] * nrow)
    ax_map = fig.add_subplot(gs[0, :])
    ax_tr = fig.add_subplot(gs[1, :])
    ax_pr = [fig.add_subplot(gs[2 + i // ncol, i % ncol]) for i in range(n)]

    # (1) map: one column of dots per crash
    sc = None
    for tc in crash_w:
        R, dte = sawtooth.crash_profile(sd, tc, r_axis(tc) - 0.01)
        sc = ax_map.scatter(np.full(len(R), tc), R * 100, c=np.clip(dte * 100, -20, 20), s=14,
                            cmap='RdBu_r', vmin=-20, vmax=20, lw=0)
    if sc is not None:
        fig.colorbar(sc, ax=ax_map, pad=0.01).set_label(r'$\Delta T_e/T_e$ across the crash [%]')
    dt = max(0.005, (t1 - t0) / 80)
    tg = np.arange(t0, t1 + dt / 2, dt)
    rinv_t = np.array([sawtooth.inversion_radius(crash_t, sd, t, r_axis(t))[0] for t in tg])
    ax_map.plot(tg, rinv_t * 100, 'k-', lw=1.5, label=f'ECE inversion radius (every {dt * 1e3:.0f} ms)')
    mb = (tb > t0) & (tb < t1)
    ax_map.plot(tb[mb], rmag[mb] * 100, color='0.4', ls='--', lw=1, label='EFIT21 magnetic axis')
    ax_map.plot(fit_t, fit_rq1 * 100, 'D', ms=8, mfc='none', mec='m', mew=2, label='kinetic fit: R(q=1) at Z=0')
    ax_map.plot(fit_t, fit_rinv * 100, '*', ms=12, color='k', label='R_inv used by the fit')
    ax_map.set_xlim(t0, t1)
    ax_map.set_ylim(62, 88)
    ax_map.set_ylabel('R at Z=0 [cm]')
    ax_map.set_xlabel('t [s]')
    ax_map.legend(fontsize=7, loc='lower left', ncol=2)
    ax_map.set_title(f'{shot}: change of ECE Te across each detected crash (one column of dots per crash; '
                     f'blue = Te drops, red = Te rises)', fontsize=10)

    # (2) GPC traces around the middle time, channels just inside / outside R_inv
    im = n // 2
    tm, rim = fit_t[im], fit_rinv[im]
    t, te = sd['t_gpc'], sd['gpc']
    m = (t > tm - 0.015) & (t < tm + 0.015)
    if np.isfinite(rim):
        Rm = sawtooth.channel_radii(sd, 'gpc', tm)
        inside = [i for i in np.argsort(Rm) if r_axis(tm) - 0.005 < Rm[i] < rim][-2:]
        outside = [i for i in np.argsort(Rm) if Rm[i] > rim][:2]
        chans = [i for i in inside + outside if np.nanmean(te[i][m]) > sawtooth.MIN_TE]
        for i, col in zip(chans, ['C0', 'C9', 'C3', 'C1']):
            where = 'inside' if i in inside else 'outside'
            ax_tr.plot(t[m] * 1e3, te[i][m], color=col, lw=0.8,
                       label=f'GPC ch{i + 1}  R={Rm[i] * 100:.1f} cm ({where} R_inv={rim * 100:.1f} cm)')
        if chans:
            ax_tr.legend(fontsize=7, loc='upper right')
    for tc in crash_t[(crash_t > tm - 0.015) & (crash_t < tm + 0.015)]:
        ax_tr.axvline(tc * 1e3, color='k', lw=0.5, alpha=0.5)
    ax_tr.set_xlabel('t [ms]')
    ax_tr.set_ylabel(r'$T_e$ [keV]')
    ax_tr.set_title(f'GPC traces around t = {tm:.3f} s (vertical lines: detected crashes); '
                    f'inside R_inv Te drops at each crash', fontsize=9)

    # (3) dTe/Te vs R across the crashes used at each time
    for a, t_fit, ri, rq in zip(ax_pr, fit_t, fit_rinv, fit_rq1):
        sel = _crashes_near(crash_t, t_fit, window)
        vals = [25.0]
        for tc in sel:
            R, dte = sawtooth.crash_profile(sd, tc, r_axis(t_fit))
            a.plot(R * 100, dte * 100, '.-', color='0.6', ms=3, lw=0.5)
            vals += list(abs(dte[(R > 0.64) & (R < 0.90)]) * 100)
        ylim = min(100.0, max(25.0, 1.15 * np.nanpercentile(vals, 90)))   # flat-top crashes are larger
        a.axhline(0, color='k', lw=0.6)
        if np.isfinite(ri):
            a.axvline(ri * 100, color='k', lw=1.5, label=f'R_inv {ri * 100:.1f} cm')
        if np.isfinite(rq):
            a.axvline(rq * 100, color='m', ls='--', lw=1.2, label=f'kinetic R(q=1) {rq * 100:.1f} cm')
        a.axvline(r_axis(t_fit) * 100, color='0.4', ls=':', label='magnetic axis')
        a.set_xlim(64, 90)
        a.set_ylim(-ylim, ylim)
        a.set_xlabel('R [cm]')
        a.set_ylabel(r'$\Delta T_e/T_e$ across crash [%]')
        a.set_title(f't = {t_fit:.3f} s: {len(sel)} crashes' + ('' if np.isfinite(ri) else ', no R_inv'),
                    fontsize=9)
        a.legend(fontsize=7)
        a.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
