# How a kEFIT kinetic equilibrium is made

This document is for people using or modifying the kEFIT pipeline. It explains what happens
between "shot number and time" and the final gEQDSK file:
- what EFIT itself does;
- what the C-Mod IDL codes (`run_efitkts` and helpers) contribute;
- what this project added for pulling, checking and fitting Thomson data, and for constraining
  q and the pressure shape.

For how to install and *run* it, see `README.md`. The tests behind each default are
recorded in `docs/development_notes.md`.

---

## 1. The idea in one paragraph

A magnetics-only EFIT (e.g. the EFIT21 tree) finds the equilibrium that best matches the
external magnetic measurements. Magnetics pin down the boundary well, but they only weakly
constrain how the current is split between the pressure term (p′) and the poloidal-current
term (FF′). So the internal profiles, Shafranov shift, q0 and the q = 1 radius are poorly
determined.

A **kinetic** EFIT adds internal information:
- the measured pressure profile from Thomson scattering, p = n_e T_e + n_i T_i;
- here also the location of the q = 1 surface, taken from the sawtooth inversion radius
  measured by ECE.

EFIT then fits magnetics, pressure and q = 1 together, solving the Grad–Shafranov equation at
every iteration.

```
 MDS+ (read only)                                         offline (no network)
 ───────────────                                          ────────────────────
 EFIT21 settings + magnetics ──► IDL: EFIT mode −5 ──► base k-file (magnetics, EFIT21 settings)
 Thomson (core + edge)       ──► IDL: get_ts_pressure ─► kinetic k-file (+ pressure points, /realr)
 TS vs interferometer        ──► frame check (warning)          │
 ECE (GPC, GPC2), B_t        ──► sawtooth crashes, R_inv        │
                                                                ▼
                                    Python: add filtering, p′ basis, p′(0)=p(1)=p′(1)=0,
                                    q = 1 at R_inv [, edge model]
                                                                │
                                    EFIT mode 2 (no network)  ◄─┘  ◄── iterate: re-map R_inv
                                                                │       (and edge model) into
                                                                ▼       the new equilibrium
                                    eqdsk/gEQDSK_kEFIT_<shot>_<ms>, plots/final_<shot>_<ms>.pdf,
                                    plots/sawtooth_check_<shot>_<ms>-<ms>.pdf (R_inv sanity check)
```

---

## 2. EFIT, briefly

- **Equilibrium model.** EFIT solves the Grad–Shafranov equation
  Δ*ψ = −μ0 R² p′(ψ) − F F′(ψ),
  with p′ and FF′ each written as a sum of basis functions with free coefficients.
- **Fit.** The coefficients, and the coil and vessel currents, are fitted by least squares to
  all the measurements. Each measurement has a weight (`FWT…`) and an uncertainty. EFIT
  alternates between solving for ψ and refitting the coefficients until it converges.
- **Input.** Everything EFIT needs for one time slice is in a **k-file**: Fortran namelists
  `IN1` (measurements and fit settings), `INWANT` (extra constraints such as q at a given
  ψ_N), and others.
- **Modes used here:**
  - **mode −5:** read the magnetic data and the fit settings for a shot/time from an MDS+
    EFIT tree, and *write a k-file* without solving;
  - **mode 2:** read a k-file, solve, and write the outputs.
- **Outputs.**
  - The **g-file** (gEQDSK) holds the equilibrium: ψ(R, Z) on a 65×65 grid, the profiles p,
    p′, F, FF′ and q on a ψ_N grid, and the boundary.
  - The **a-file** holds scalars such as χ², βp, li, q95 and shape.
  - With `IOUT=1`, `fitout.dat` holds fit diagnostics, including EFIT's own pressure χ²
    for each point.
- **Basis choices:**
  - EFIT21 (magnetics only) uses a 2-term polynomial for p′ and a 3-term polynomial for FF′.
  - Kinetic fits need a more flexible p′, so they use a **tension spline** (`KPPFNC=6`) with
    knots at chosen ψ_N (`PPKNT`).
  - Coefficients are `KPPCUR = 2 × KPPKNT`: a value and a curvature per knot.

---

## 3. What the C-Mod IDL codes do

These are J. Wolfe's codes in `/mnt/home/wolfe/idl/run_efit/`; local, safety-patched copies
are in `kefit/idl/`. The pipeline calls `kefit/idl/run_kefit.pro`, a thin wrapper, **once per
time slice**, with `/realr` and `sigpr=1`.

### 3.1 `run_efitkts.pro` (the driver)

1. **Base k-file:** `spawn_efitk` writes a small shell script (`RUN_EFIT.COM`) that runs the
   EFIT binary in **mode −5**, with the shot, time and source tree (`efit21`). The result is
   `k<shot>.<ms>`, containing EFIT21's magnetic data and settings, including its FF′
   polynomial and its q0 "prior" (`FWTQA=1, QVFIT=0.95`).
2. **Equilibrium information** from the same tree: the R_mid ↔ ψ_N table, volume, q,
   F, ψ_axis and ψ_boundary. This is used to map Thomson points and to set up the pressure.
3. **Thomson pressure:** calls `get_ts_pressure` (3.2).
4. **Total pressure:** p = factor × p_e.
   - factor = 2 by default, i.e. **Ti = Te and n_i = n_e**.
   - If a neutron-derived central Ti exists, Ti/Te is scaled from the axis value with the
     electron–ion equilibration time.
   - Options exist for Zeff dilution (`zeff=`), HIREX Ti, and a fast-ion "tail" pressure, but
     those are **not used by the pipeline**.
   - Errors (`SIGPRE`) are the propagated Thomson errors × factor.
5. **Pressure namelist entries:** `KPRFIT=1` (fit pressure), `NPRESS`, `PRESSR`, `SIGPRE`,
   `ZPRESS`, and `RPRESS`.
   - By default `RPRESS = −ψ_N`. A negative value means "this point is at that ψ_N",
     taken from the magnetics-only EFIT.
   - **With `/realr`, `RPRESS = R`** (the real major radius) and `ZPRESS = Z`. EFIT then
     maps each point to ψ itself, in its *current* equilibrium, at every iteration. This is
     what makes the fit self-consistent.
   - Points beyond ψ_N = 1 are dropped, except the first one outside.
   - An `EDAT` namelist with the Thomson Te and ne is written for reference.
6. **Knots:** `[0, 0.3, 0.91 … 0.99, 1]` by default. That set suits an H-mode pedestal;
   the pipeline replaces it (section 4.2).
7. **`edit_kfile`** appends these entries to a copy of the base k-file, giving
   `qx<shot>.<ms>`.
8. **`/RUNEFIT`** would then run mode 2 and write the result into an MDS+ tree.
   **This is disabled in the local copy** (section 5).

### 3.2 `get_ts_pressure.pro` (Thomson data)

- **Data:**
  - core Thomson: `\yag_new.results.profiles:te_rz, ne_rz, te_err, ne_err, r_mid_t`;
  - edge Thomson: `.yag_edgets.results:te, ne, rmid`, `.yag_edgets.data:fiber_z`, with
    errors from `\ts_te_err` and `\ts_ne_err`.
- **Time:** the Thomson frame nearest the requested time. Frames are 100 Hz, i.e. every 10 ms.
- **Cleaning:** this is minimal.
  - Core channels need Te > 0 and ne > 0.
  - Points with zero or non-finite values or errors are dropped.
  - Known-bad edge channels are only listed for 2010–11 shots.
  - **There is no outlier rejection.**
- **Median filter (important):** when **3 or more times** are requested in one call, the core
  Te and ne get a 3×3 median over (requested times × channels). That mixes each middle
  time's profile with its neighbouring *requested* times, however far apart they are. The
  pipeline therefore calls IDL **once per time**.
- **Mapping:** ψ_N comes from the EFIT R_mid table at the nearest EFIT time.
- **Pressure:** p_e = e n_e T_e, with σ from the Te and ne errors.

### 3.3 Other helpers

- `edit_kfile.pro` inserts namelist entries. The local copy also forces `MDSOUT=0`.
- `find_nml_end.pro` finds the end of a namelist. It was **rewritten locally**: the original
  ignored double-quoted strings, so it once put the pressure block *inside* `TABLE_DIR="…"`,
  silently re-enabling MDS+ output.
- `spawn_efitk.pro` launches EFIT. The local copy refuses mode 2.
- `setup_kefit.pro` sets up `!path` and compiles everything in the right order. The original
  `@` include paths no longer exist. It is a template: the pipeline writes a copy with the
  installed `kefit/idl` path filled in, and passes `LD_LIBRARY_PATH` (for the EFIT binary) to IDL.

---

## 4. What kEFIT adds (Python, `kefit/`)

### 4.1 Thomson checks and filtering

- **Frame check against the interferometer** (`kefit/thomson.py`).
  - On many 2011–2014 shots, alternate Thomson frames have different density calibrations
    (differences of about 6–40 % against the interferometer).
  - For each time, the Thomson density is integrated along the vertical TS chord and compared
    with the nearest TCI chord. The pipeline warns outside 0.8–1.2.
  - `--ts-scale-tci` multiplies the frame's pressure points (and errors) by TCI/TS;
    `--ts-frames agree` moves each time to a nearby frame that agrees with the TCI.
- **Edge filter.**
  - Pressure points whose Thomson σTe/Te > 1 get weight 0 (`FWTPRE=0`).
  - These are mostly separatrix and SOL points with nonsense fits: Te ≈ 0.7 keV ± 1 keV at
    ψ_N ≈ 1 in the rampdown. Left in, they drove spurious edge gradients.
- **Boundary point.** An extra pressure point, p(ψ_N = 1) = 0 ± 0.5 kPa.
  - With a spline p′, EFIT's boundary pressure is otherwise free. Without data near the edge
    it drifted to 16–27 kPa.
  - It is justified by edge Thomson seeing SOL temperatures of a few eV.

### 4.2 The pressure basis

| setting | value | reason |
|---|---|---|
| knots `PPKNT` | `[0, .25, .5, .75, .9, 1]` | spread across the profile; the 0.9 knot lets a flat-top edge gradient through. The IDL default (12 knots, 9 of them in 0.91–0.99) overfits the 10–12 rampdown points |
| tension `PPTENS` | 20 | p′ close to piecewise-linear between knots, so no overshoot. Tension 5 produced hollow cores |
| `KPPBDRY/PPBDRY` | p′ = 0 at the first and last knot | p′(0) = 0 (regular axis) and p′(1) = 0 (no pressure-driven edge current). Without it the fits had 2–4 MA/m² of current at the LCFS |
| FF′ | unchanged: EFIT21's 3-term polynomial | |

Only *zero* values can be fixed at knots. Fixing p′ to nonzero values (`PPBDRY ≠ 0`) breaks
EFIT's fit.

### 4.3 q = 1 from the sawtooth inversion radius

Magnetics plus pressure do not determine q0. Without extra information, EFIT21's
q0 = 0.95 ± 0.3 prior is what actually sets it. Sawtoothing C-Mod plasmas (typically through
flat-top and much of the ramp-down) give a measurable q = 1 surface.

- **Crash detection** (`kefit/sawtooth.py`):
  - Te drops on the GPC ECE channel nearest the magnetic axis.
  - When B_t changes (e.g. ramp-down) the ECE resonances move. The channel used is re-chosen
    every 10 ms.
  - Channel radii past their last stored time are scaled with B_t.
- **Inversion radius R_inv:**
  - ΔTe/Te across each crash on the low-field-side GPC and GPC2 channels, averaged over the
    crashes within ±20 ms;
  - first zero crossing going outward, at Z = 0;
  - uncertain by about ±1 cm.
  - Soft X-ray agrees to about 1 cm when ICRF is off. During ICRF-heated crashes it is not a
    Te proxy, so ECE is used.
- **Constraint** (as `run_efitkts /sawtooth` writes it):
  - `IN1: FWTQA=0`, which removes the q0 prior;
  - `INWANT: NQWANT=1, FQSIW=1, FWTXXQ=1, SIWANTQ=ψ_N`, i.e. q = 1 at ψ_N = SIWANTQ.
- **Self-consistency:**
  - SIWANTQ is a fixed ψ_N, but R_inv is a position. So the pipeline iterates: run EFIT, find
    ψ_N of R_inv in the *new* equilibrium, set SIWANTQ to it, and rerun.
  - The update is under-relaxed after the first step.
  - It stops when ψ_N changes by < 0.005, which is EFIT's run-to-run noise level (about
    1 mm in R).
- **Soft constraint:** q at R_inv typically ends up 0.98–1.02. Where the core q is very flat it
  can stay about 5% off (flagged).

### 4.4 Edge model (`--edge-model on|auto|off`)

EFIT cannot impose p ≥ 0 or a monotonic pressure. In the ramp-down only 1–3 Thomson points
may survive beyond mid-radius, and the spline can make bumps or p < 0. With the edge model:

- **Beyond ψ_m** (default 0.5), the Thomson points get weight 0. They are replaced by
  synthetic pressure points every 0.05 in ψ_N, with error max(5%, 0.5 kPa), from the monotone
  model
  p(ψ_N) = p_m ((1 − ψ_N)/(1 − ψ_m))^α, with 1.5 ≤ α ≤ 10.
- **The model:**
  - p_m is the previous iteration's EFIT pressure at ψ_m, so p is continuous there;
  - α is fitted to the Thomson points beyond ψ_m;
  - p(1) = 0, p′(1) = 0, and p falls monotonically.
- **Refitting:** the model is refitted every iteration, together with the q = 1 location.
- **Inside ψ_m** the core is still fitted freely to the Thomson data.

`on` uses it always (recommended in the ramp-down). The default `auto` decides for each time: the
time is first fitted without the model, and if the pressure rises outward by more than 1 kPa the
model is tried. It is kept only if χ² per replaced Thomson point is at most 4 (or if the plain fit
has p < −1 kPa). The model cannot make a pedestal (α is at its 1.5 floor and the Thomson points lie
well above it), so at such times the plain fit is kept, with a warning about its pressure bump.

### 4.5 Quality checks reported for each time

- EFIT error flags: #19 means not converged; #1 and #4 mean a poor fit.
- Pressure: whether it is monotonic, and its minimum.
- q at R_inv, and convergence of the q = 1 location.
- Pressure χ² per Thomson point, evaluated in the final geometry.
- βp, li, q0, ψ_N(q=1) and q95.

All of these are in `logs/summary_<tag>.json` and `logs/summary.txt`.

---

## 5. MDS+ safety (why nothing can be overwritten)

The EFIT21 settings that mode −5 copies into the base k-file say **`MDSOUT=1`,
`MDS_TREE='efit21'`**, i.e. "write the result to EFIT21". The original `run_efitkts` writes
kinetic results to EFIT01. The layers below stop any of that from happening:

1. **IDL copies.**
   - `MDSOUT=0` is forced in every k-file.
   - `/RUNEFIT` and EFIT mode 2 raise an error.
   - The tree-writing block is commented out.
2. **Mode −5.** It only reads the tree and writes k-files.
3. **Every mode-2 run:**
   - the run copy gets `MDSGREEN=0` (Green tables read from `kefit/green_local/`, through a
     `green` link in the run folder, not from MDS+);
   - `kefit.checker` (`kefit-check-kfile`) must confirm every `MDSOUT` is 0, `MDSGREEN` is 0, and that no
     namelist text is hidden inside quoted strings;
   - EFIT runs in a namespace with no network at all: the first of `unshare -rn`,
     `unshare -Un`, `bwrap --unshare-net` that works on the machine, verified at the start of
     every run (the MDS+ server must be unreachable from inside, by name and by IP address).
4. **Automatic backup and check.**
   - Before anything reads MDS+, EFIT21 and EFIT01 for the shot are backed up read-only to
     `<base>/backup/`.
   - At the end, every record is compared byte-for-byte, and any node that has gained data is
     flagged. Failures are reported loudly, with exit code 2.
   - If the check passes, the backup is deleted, so that `backup/` (about 100 MB per shot) does
     not fill up a user's folder unnoticed. `--keep-backup` keeps it; a failed check always
     keeps it; backups made with `kefit-backup` are permanent. Several runs of one shot share a
     backup (a lock and in-use markers), and the last one to finish deletes it.

---

## 6. EFIT input variables: who sets what

| variables | set by | value / meaning |
|---|---|---|
| magnetics, coil currents, `FWT…`, `KFFCUR=3`, `FWTQA=1`, `QVFIT=0.95`, `MDSOUT=1`, `MDS_TREE` | EFIT mode −5 from EFIT21 | magnetics-only setup |
| `KPRFIT=1`, `NPRESS`, `RPRESS` (=R, `/realr`), `ZPRESS`, `PRESSR`, `SIGPRE`, `KPPFNC=6`, `EDAT` | `run_efitkts` / `get_ts_pressure` | Thomson pressure, spline p′ |
| `MDSOUT=0`, `KEQDSK=1` | local IDL copies | no MDS+ output; ASCII g/a files |
| `FWTPRE` (filter), boundary point, edge-model points | pipeline (`kefit/kinetic.py`) | 4.1, 4.4 |
| `KPPKNT`, `PPKNT`, `KPPCUR`, `PPTENS`, `KPPBDRY`, `PPBDRY` | pipeline | 4.2 |
| `FWTQA=0`; INWANT `NQWANT`, `FWTXXQ`, `FQSIW`, `JWANTM`, `SIWANTQ` | pipeline | 4.3 |
| `MDSGREEN=0`, `TABLE_DIR`, `IOUT=1` | pipeline (`kefit/efit.py`) | offline tables; fit diagnostics |

The pipeline never edits existing lines. It **appends** `NAME= value` lines at the end of a
namelist; with gfortran the last value of a repeated variable wins. The final k-file of each
equilibrium is saved as `kfile_kEFIT_<tag>`, so every setting can be inspected and the run
reproduced.

---

## 7. Known limitations

- **p = 2 p_e** (Ti = Te, Zeff = 1); Zeff > 1 or Ti < Te would lower the kinetic pressure.
- **No fast-ion pressure** with ICRF heating.
- **R_inv:** uncertain by about ±1 cm; q = 1 is imposed at the inversion radius, which is
  close to but not exactly the q = 1 radius.
- **Corners in p′:** tension 20 gives p′ corners at the knots, and so mild corners in J_φ.
- **Edge model at flat-top:** see 4.4.
- **Tested on** shots from 2011, 2012, 2014 and 2016, at ramp-up, flat-top and ramp-down.
