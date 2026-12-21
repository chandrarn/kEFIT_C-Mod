"""Step 4: the kinetic EFIT fit for one time slice. See docs/WORKFLOW.md.

Starting from the IDL kinetic k-file (/realr: RPRESS = R of each TS point), these IN1 /
INWANT entries are appended (last value wins) and checked to be the effective values:

  pressure data   FWTPRE = 0 for TS points with sigma_Te/Te > MAX_REL_TE_ERR
                  + boundary point p(psi_N = 1) = 0 +- P_BDRY_SIG
  p' basis        spline knots PP_KNOTS (KPPKNT, PPKNT, KPPCUR = 2 KPPKNT), tension PP_TENSION
                  p'(0) = p'(1) = 0: KPPBDRY = 1 at the first and last knot, PPBDRY = 0
  q = 1           FWTQA = 0 (removes EFIT21's q0 = 0.95 +- 0.3 prior) and INWANT
                  NQWANT = 1, FWTXXQ = Q1_WEIGHT, FQSIW = 1, JWANTM = 1, SIWANTQ = psi_N of the
                  ECE sawtooth inversion radius (as run_efitkts /sawtooth does)

SIWANTQ is a fixed psi_N but the inversion radius is a position, so it is iterated: map
R_inv (Z = 0) into each run's own equilibrium and rerun until psi_N changes < TOL_PSI
(after the first update the new SIWANTQ is the mean of the old one and the re-mapped
value, which damps 2-cycles).

Optional EDGE MODEL (edge='on' or 'auto'; a kEFIT extension): EFIT cannot
impose p >= 0 or a monotonic p, so beyond psi_m the TS points get FWTPRE = 0 and are
replaced by synthetic points (every EDGE_STEP in psi_N, error max(EDGE_REL_SIG, P_BDRY_SIG))
from the monotone model
        p(psi_N) = p_m ((1 - psi_N) / (1 - psi_m))^alpha,     alpha in [1.5, 10],
p_m = the previous iteration's EFIT p(psi_m) (continuity), alpha fitted to the TS points
beyond psi_m (or, with none, set by continuity of p' at psi_m). The model is refitted every
iteration. (Fixing p' at the knots to the model with PPBDRY does NOT work: nonzero fixed
p' values break the EFIT fit.)
"""
import os
import json
import numpy as np

from . import config
from .namelist import read_namelist, fmt
from .efit import prepare_run, run_efit, read_gfile, psin_at, read_afile, efit_flags, li3


###############################################################################
# Pressure data
###############################################################################
def edge_filter(text):
    """FWTPRE (1/0) per pressure point: 0 where the TS sigma_Te/Te > MAX_REL_TE_ERR.
    Te and its error are in the EDAT namelist run_efitkts writes (same points, same Z)."""
    in1, edat = read_namelist(text, 'IN1'), read_namelist(text, 'EDAT')
    n = in1['npress']
    if edat['npteth'] != n or not np.allclose(in1['zpress'][:n], edat['zteth'][:n]):
        raise ValueError('EDAT Te points do not match the pressure points')
    te, ste = np.array(edat['tethom'][:n]), np.array(edat['sgteth'][:n])
    return np.where(ste / te > config.MAX_REL_TE_ERR, 0.0, 1.0)


def ts_points(text):
    """The Thomson pressure points of the IDL kinetic k-file (IN1 arrays, first NPRESS values):
    rpress/zpress = position [m] (/realr), pressr = total pressure [Pa], sigpre = its error [Pa]."""
    in1 = read_namelist(text, 'IN1')
    n = in1['npress']
    return {k: np.array(in1[k][:n], float) for k in ('rpress', 'zpress', 'pressr', 'sigpre')}


def edge_model(text, eq, psi_m):
    """Monotone edge model beyond psi_m in equilibrium `eq` (see module docstring)."""
    ts = ts_points(text)
    fwt = edge_filter(text)
    # anchor: the previous EFIT run's pressure at psi_m, so the model joins the core fit
    p_m = float(np.interp(psi_m, eq['psin'], eq['pres']))
    # TS points beyond psi_m (in the previous run's geometry) are replaced by the model
    psin = psin_at(eq, ts['rpress'], ts['zpress'])
    beyond = psin > psi_m
    use = (fwt > 0) & beyond & (psin < 1.0)
    alphas = np.arange(config.EDGE_ALPHA[0], config.EDGE_ALPHA[1] + 1e-4, 0.01)
    model = lambda x, al: p_m * ((1 - x) / (1 - psi_m)) ** al
    if use.any():
        # alpha: least-squares fit to the (weighted) TS points beyond psi_m, by a plain scan
        x, y, w = psin[use], ts['pressr'][use], 1.0 / ts['sigpre'][use] ** 2
        chi2 = [np.sum(w * (y - model(x, al)) ** 2) for al in alphas]
        alpha = float(alphas[int(np.argmin(chi2))])
    else:
        # no usable TS points: choose alpha so that dp/dpsi_N is continuous at psi_m
        # (g-file p' is per Wb/rad, so multiply by (psi_bdry - psi_axis) to get dp/dpsi_N)
        dp_dpsin = float(np.interp(psi_m, eq['psin'], eq['pprime'])) * (eq['sibdry'] - eq['simag'])
        alpha = float(np.clip(-dp_dpsin * (1 - psi_m) / p_m, alphas[0], alphas[-1]))
    # synthetic points from psi_m + EDGE_STEP up to 0.95 (psi_N = 1 has the boundary point)
    syn_psi = np.round(np.arange(psi_m + config.EDGE_STEP, 0.95 + 1e-9, config.EDGE_STEP), 4)
    syn_p = model(syn_psi, alpha)
    return {'psi_m': psi_m, 'p_m': p_m, 'alpha': alpha, 'n_ts': int(use.sum()), 'replace': beyond,
            'syn_psi': syn_psi, 'syn_p': syn_p, 'syn_sig': np.maximum(config.EDGE_REL_SIG * syn_p, config.P_BDRY_SIG)}


def edge_misfit(text, eq, psi_m):
    """chi2 per point of the good TS points beyond psi_m (those the edge model replaces) against the
    pressure of `eq`; 0 if there are none."""
    ts = ts_points(text)
    psin = psin_at(eq, ts['rpress'], ts['zpress'])
    use = (edge_filter(text) > 0) & (psin > psi_m) & (psin < 1.0)
    if not use.any():
        return 0.0
    fit = np.interp(psin[use], eq['psin'], eq['pres'])
    return float(np.mean(((ts['pressr'][use] - fit) / ts['sigpre'][use]) ** 2))


def pressure_entries(text, edge=None):
    """IN1 entries for the pressure data: filtered TS points, the boundary point, and
    (optionally) the edge-model points."""
    ts = ts_points(text)
    fwt = edge_filter(text)
    if edge is not None:
        fwt = np.where(edge['replace'], 0.0, fwt)
    # RPRESS > 0: a position R [m] (EFIT maps it to psi_N itself every iteration);
    # RPRESS < 0: a fixed psi_N = -RPRESS. The boundary point is RPRESS = -1 (psi_N = 1).
    rp, zp = list(ts['rpress']) + [-1.0], list(ts['zpress']) + [0.0]
    p, sig, w = list(ts['pressr']) + [0.0], list(ts['sigpre']) + [config.P_BDRY_SIG], list(fwt) + [1.0]
    if edge is not None:
        n = len(edge['syn_psi'])
        rp += list(-edge['syn_psi']); zp += [0.0] * n
        p += list(edge['syn_p']); sig += list(edge['syn_sig']); w += [1.0] * n
    return {'NPRESS': str(len(rp)), 'RPRESS': fmt(rp), 'ZPRESS': fmt(zp), 'PRESSR': fmt(p),
            'SIGPRE': fmt(sig), 'FWTPRE': fmt(w)}


def fit_entries(text, siwantq, edge=None):
    """All IN1 and INWANT entries of a kinetic run (see the module docstring for what each
    one does). siwantq = psi_N of the q = 1 constraint, or None for no q = 1 constraint."""
    knots = config.PP_KNOTS
    in1 = pressure_entries(text, edge)
    in1.update({'KPPKNT': str(len(knots)), 'PPKNT': fmt(knots), 'KPPCUR': str(2 * len(knots)),
                'PPTENS': f'{config.PP_TENSION:.1f}'})
    if config.PP_ZERO_ENDS:
        # KPPBDRY = 1 fixes p' at that knot to the PPBDRY value (only 0 works reliably)
        in1['KPPBDRY'] = ', '.join(['1'] + ['0'] * (len(knots) - 2) + ['1'])
        in1['PPBDRY'] = ', '.join(['0.0'] * len(knots))
    inwant = None
    if siwantq is not None:
        in1['FWTQA'] = '0.0'          # drop the q0 prior inherited from EFIT21
        inwant = {'NQWANT': '1', 'FWTXXQ': f'{config.Q1_WEIGHT:.1f}', 'FQSIW': '1.0',
                  'JWANTM': '1', 'SIWANTQ': f'{siwantq:.5f}'}
    return in1, inwant


def verify_effective(kfile, in1, inwant):
    """Check that the appended entries are the values EFIT will read (the last value of a
    repeated namelist variable wins, so a typo in a key would otherwise go unnoticed)."""
    text = open(kfile).read()
    eff = read_namelist(text, 'IN1')
    assert eff['npress'] == int(in1['NPRESS'])
    assert np.allclose(eff['fwtpre'][:eff['npress']], [float(x) for x in in1['FWTPRE'].split(',')])
    assert eff['kppknt'] == len(config.PP_KNOTS) and np.allclose(eff['ppknt'][:len(config.PP_KNOTS)], config.PP_KNOTS)
    assert eff['pptens'] == config.PP_TENSION
    if inwant:
        assert eff['fwtqa'] == 0.0
        w = read_namelist(text, 'INWANT')
        assert w['nqwant'] == 1 and abs(w['siwantq'] - float(inwant['SIWANTQ'])) < 1e-4


###############################################################################
# Iteration
###############################################################################
def run_kinetic(kin_kfile, rundir, siwantq, edge=None):
    """One offline EFIT run in `rundir` from the IDL kinetic k-file plus the kEFIT entries.
    Returns the g-file path."""
    text = open(kin_kfile).read()
    in1, inwant = fit_entries(text, siwantq, edge)
    name = prepare_run(kin_kfile, rundir, in1=in1, inwant=inwant, kinetic=True)
    verify_effective(os.path.join(rundir, name), in1, inwant)
    g = run_efit(rundir, name)
    if g is None:
        raise RuntimeError(f'EFIT produced no g-file in {rundir}; see its logfile')
    return g


def fit_time(shot, t, kfiles, r_inv, workdir, edge='off', psi_m=config.EDGE_PSI_M, log=print):
    """Kinetic fit at one time. kfiles = (base k-file, kinetic k-file); r_inv [m] or nan.

    Runs, each in its own directory under `workdir`:
      mag        magnetics-only EFIT (reference, and the geometry the first kinetic run starts from)
      kin_it<k>  kinetic fit, iterated until the q = 1 location (SIWANTQ) is self-consistent
      edge_it<k> the same with the monotone edge model, iterated until both SIWANTQ and the
                 edge model (p_m, alpha) are self-consistent. edge = 'on': always; 'auto': only
                 if the kin stage's p(psi_N) rises by more than EDGE_AUTO_RISE and the edge model
                 does not miss the TS points it replaces (EDGE_MAX_CHI2); 'off': never
    Returns a dict describing the final run (rundir, g-file), the full history and settings;
    'converged' is True only if every stage converged within MAX_IT runs."""
    base, kin = kfiles
    os.makedirs(workdir, exist_ok=True)
    # magnetics-only run: reference and starting geometry
    mag_dir = os.path.join(workdir, 'mag')
    g_mag = run_efit(mag_dir, prepare_run(base, mag_dir, kinetic=False))
    if g_mag is None:
        raise RuntimeError(f'magnetics-only EFIT failed in {mag_dir}')
    eq_prev = read_gfile(g_mag)
    use_q1 = bool(np.isfinite(r_inv))
    if not use_q1:
        log(f'    WARNING: t = {t} s: no sawtooth inversion radius; q = 1 not constrained (EFIT21 q0 prior kept)')
    history = []

    def iterate(stage, eq_prev, with_edge):
        """Rerun EFIT until the inputs that depend on the geometry stop changing.
        Returns (final equilibrium, final history entry, converged?)."""
        model = None                  # edge model of the previous run (None: first run)
        psi = float(psin_at(eq_prev, r_inv, 0.0)[0]) if use_q1 else None
        converged = False
        for it in range(config.MAX_IT):
            new_model = edge_model(open(kin).read(), eq_prev, psi_m) if with_edge else None
            rundir = os.path.join(workdir, f'{stage}_it{it}')
            g = run_kinetic(kin, rundir, psi, new_model)
            eq = read_gfile(g)
            psi_new = float(psin_at(eq, r_inv, 0.0)[0]) if use_q1 else None
            q_inv = float(np.interp(psi_new, eq['psin'], eq['q'])) if use_q1 else None
            entry = {'stage': stage, 'it': it, 'rundir': rundir, 'gfile': g, 'siwantq': psi,
                     'psin_rinv_out': psi_new, 'q_at_rinv': q_inv, 'q0': float(eq['q'][0])}
            msg = f'    {stage} it{it}: q0 {eq["q"][0]:.3f}'
            if use_q1:
                msg += f', SIWANTQ {psi:.4f} -> R_inv at psi_N {psi_new:.4f} (q {q_inv:.3f})'
            converged = (not use_q1) or abs(psi_new - psi) < config.TOL_PSI
            if new_model is not None:
                # the edge model also has to settle: compare with the previous run's model
                entry.update({'edge_p_m': new_model['p_m'], 'edge_alpha': new_model['alpha'],
                              'edge_n_ts': new_model['n_ts']})
                msg += f'; edge model p_m {new_model["p_m"]/1e3:.1f} kPa, alpha {new_model["alpha"]:.2f}'
                if model is None:
                    converged = False
                else:
                    change = max(abs(new_model['alpha'] / model['alpha'] - 1), abs(new_model['p_m'] / model['p_m'] - 1))
                    converged = converged and change < config.TOL_EDGE
                model = new_model
            history.append(entry)
            log(msg)
            if converged:
                break
            eq_prev = eq
            if use_q1:
                # under-relaxation after the first update damps the 2-cycles seen when q is
                # flat near the inversion radius (psi_N flipping by ~0.004 between runs)
                psi = psi_new if it == 0 else 0.5 * (psi + psi_new)
        return eq, entry, converged

    if edge is True or edge is False:                       # older callers passed a bool
        edge = 'on' if edge else 'off'
    eq, final, converged = iterate('kin', eq_prev, False)
    use_edge, misfit = edge == 'on', None
    if edge == 'auto':
        p = eq['pres']
        rise = float(np.max(p - np.minimum.accumulate(p)) / 1e3)      # kPa, 0 if monotonic
        p_min = float(p.min() / 1e3)
        use_edge = rise > config.EDGE_AUTO_RISE
        log(f'    edge model auto: p rises by {rise:.2f} kPa -> ' + ('edge stage' if use_edge else 'not needed'))
    if use_edge:
        eq_edge, final_edge, conv_edge = iterate('edge', eq, True)
        misfit = edge_misfit(open(kin).read(), eq_edge, psi_m)
        if edge == 'auto' and misfit > config.EDGE_MAX_CHI2 and p_min > config.EDGE_NEG_P:
            use_edge = False                       # e.g. a pedestal: keep the plain fit
            log(f'    edge model auto: misses the TS points beyond psi_N {psi_m:g} '
                f'(chi2 {misfit:.1f} per point) -> plain fit kept')
        else:
            final, converged = final_edge, converged and conv_edge
    return {'shot': shot, 't': t, 'r_inv': float(r_inv) if use_q1 else None,
            'edge_mode': edge, 'edge_model': use_edge,           # edge_model: the edge stage was used
            'edge_misfit': misfit,                               # chi2 per replaced TS point, None: not tried
            'psi_m': psi_m if use_edge else None, 'final': final, 'mag_gfile': g_mag, 'history': history,
            'converged': converged}


def quality(result, kin_kfile):
    """Summary numbers for the final equilibrium (written to summary_<tag>.json/summary.txt)."""
    f = result['final']
    eq = read_gfile(f['gfile'])
    a = read_afile(os.path.join(os.path.dirname(f['gfile']), 'a' + os.path.basename(f['gfile'])[1:]))
    q = eq['q']
    # psi_N of the (outermost) q = 1 surface; 0 if q > 1 everywhere
    below = np.where(q < 1)[0]
    psi_q1 = float(np.interp(1.0, q[:below[-1] + 2], eq['psin'][:below[-1] + 2])) if len(below) else 0.0
    # pressure chi^2 per used TS point, TS mapped in the final equilibrium itself
    text = open(kin_kfile).read()
    ts = ts_points(text)
    fwt = edge_filter(text)
    psin = psin_at(eq, ts['rpress'], ts['zpress'])
    if result['edge_model']:
        fwt = np.where(psin > result['psi_m'], 0.0, fwt)      # replaced by the edge model
    used = (fwt > 0) & (psin <= 1)
    chi_p = float(np.mean(((np.interp(psin[used], eq['psin'], eq['pres']) - ts['pressr'][used]) / ts['sigpre'][used]) ** 2))
    p = eq['pres']
    return {'chi2_mag': a['tsaisq'], 'betap': a['betap'], 'li': a['ali'], 'li3': li3(f['gfile']),
            'li3_mag': li3(result['mag_gfile']), 'q0': float(q[0]),
            'psin_q1': psi_q1, 'q95': float(np.interp(0.95, eq['psin'], q)),
            'q_at_rinv': f['q_at_rinv'], 'R_axis_cm': eq['rmag'] * 100,
            'chi2_p_per_ts_point': chi_p, 'n_ts_used': int(used.sum()),
            'p0_kPa': p[0] / 1e3, 'p_min_kPa': float(p.min() / 1e3),
            # largest rise of p(psi_N) above its running minimum: 0 for a monotonic profile
            'p_max_rise_kPa': float(np.max(p - np.minimum.accumulate(p)) / 1e3),
            'efit_flags': efit_flags(f['rundir'])}


def save_json(path, obj):
    """json.dump that also accepts numpy scalars and arrays."""
    def conv(o):
        if isinstance(o, (np.floating, np.integer)):
            return o.item()
        if isinstance(o, np.ndarray):
            return o.tolist()
        raise TypeError(type(o))
    with open(path, 'w') as fh:
        json.dump(obj, fh, indent=1, default=conv)
