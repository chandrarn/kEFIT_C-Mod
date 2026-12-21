# kEFIT: kinetic EFIT for Alcator C-Mod

`kefit` makes kinetic EFIT equilibria (gEQDSK files) for C-Mod shots, offline. Each
equilibrium is constrained by:

- the magnetics, with the settings of the shot's EFIT21 tree;
- the Thomson-scattering (TS) pressure profile;
- q = 1 at the sawtooth inversion radius measured by ECE;
- regularity conditions that keep p(ψ_N) smooth and zero at the edge, and optionally an edge
  model that keeps it monotonic.

It wraps the C-Mod IDL routine `run_efitkts` (only to write the EFIT input "k-files") and runs
EFIT itself from Python, iterating until the constraints are self-consistent. It also produces
diagnostic figures and time-series plots.

[docs/WORKFLOW.md](docs/WORKFLOW.md) explains how the fit works: EFIT, the IDL codes, and
the Thomson and sawtooth additions.

**Nothing is ever written to MDS+.** The pipeline only reads MDS+, runs EFIT with no network
access, and checks the EFIT trees before and after every run (see [MDS+ safety](#mds-safety)).

---

## Contents

1. [Requirements](#requirements)
2. [Installation](#installation)
3. [Where the output goes](#where-the-output-goes)
4. [Examples](#examples)
5. [Command-line options](#command-line-options)
6. [What the pipeline does](#what-the-pipeline-does)
7. [Fit choices and the edge model](#fit-choices-and-the-edge-model)
8. [Time series and the Thomson calibration](#time-series-and-the-thomson-calibration)
9. [Outputs](#outputs)
10. [Warnings and troubleshooting](#warnings-and-troubleshooting)
11. [MDS+ safety](#mds-safety)
12. [Limitations](#limitations)
13. [Package layout](#package-layout)

---

## Requirements

A C-Mod Linux workstation (tested on the PSFC machines mfews-rianc, Ubuntu 24.04, and mfews03, mfews04 and mfews05,
Ubuntu 26.04) with:

- **MDS+ read access** to the C-Mod data server `alcdata`, and the MDSplus Python package of
  the system install (`/usr/local/mdsplus/python`);
- **the MDS+ tree paths** (`default_tree_path`, ...) set in your shell. Login shells on the
  `mfews` machines set them from `/etc/profile.d/mdsplus.sh`; a non-interactive shell (e.g. a
  command run through `ssh host '...'`) may not, so use `bash -lc '...'` there. Without them the
  pipeline stops before doing anything (`TreeNOPATH`);
- **IDL** on the `PATH` (`idl`), used only to write k-files;
- **read access** to the C-Mod EFIT installation (`/usr/local/cmod/codes/efit/bin/efitd6565d`),
  to `/usr/local/cmod/idl`, and to J. Wolfe's original `run_efitkts` routines. These are found
  automatically under `/mnt/home/wolfe` or `/home/wolfe` (home folders are mounted differently
  on different machines); set `KEFIT_WOLFE_DIR` if they are elsewhere;
- **Python 3.12**: `/usr/bin/python3.12` if the machine has it. Otherwise (e.g. Ubuntu 26.04,
  which ships Python 3.14) `setup_venv.sh` uses `uv` to provide a Python 3.12, downloading it
  the first time (internet access needed once);
- **a way to run EFIT without network access**, without root: the first of `unshare -rn`,
  `unshare -Un` and `bwrap --unshare-net` that works on the machine is used, after checking that
  the MDS+ server really cannot be reached from inside it. (On Ubuntu 26.04, `unshare -rn` is
  blocked by AppArmor and `unshare -Un` is used.) If none works, the pipeline refuses to start.

The EFIT binary needs `libgfortran.so.4`, which newer Ubuntu releases no longer ship; a copy
is included in the package (`kefit/lib`) and used automatically.

The source folder may appear under different paths on different machines (e.g.
`/mnt/home/rianc/Documents/kEFIT` or `/home/rianc/Documents/kEFIT`); either works.

---

## Installation

The source folder (`/mnt/home/rianc/Documents/kEFIT`, or your own copy of it) can be
read-only: the environment and all outputs go to folders you choose.

### Option 1: the setup script (recommended)

```bash
/mnt/home/rianc/Documents/kEFIT/setup_venv.sh ~/.venvs/kefit
source ~/.venvs/kefit/bin/activate
kefit-run --help
```

`setup_venv.sh [VENV_DIR] [--force] [--editable]`:

- creates a virtual environment in `VENV_DIR` (default `~/.venvs/kefit`), with `uv` if it is
  available, otherwise with `python3.12 -m venv` and `pip`;
- installs the exact package versions in `requirements.txt`, then `kefit` itself;
- adds the system MDSplus package to the environment, so no `PYTHONPATH` is needed;
- `--force` rebuilds an existing environment. `--editable` installs `kefit` in editable mode,
  for working on the code.

If Python 3.12 or MDSplus are elsewhere on your machine, set `KEFIT_PYTHON=/path/to/python3.12`
or `MDSPLUS_PYTHON=/path/to/mdsplus/python` before running the script.

### Option 2: by hand with uv or pip

Run these **from the kEFIT source folder**: `requirements.txt` refers to the eqtools wheel by
a relative path.

```bash
cd /mnt/home/rianc/Documents/kEFIT

# with uv
uv venv --python /usr/bin/python3.12 ~/.venvs/kefit
uv pip install --python ~/.venvs/kefit/bin/python --no-deps -r requirements.txt
uv pip install --python ~/.venvs/kefit/bin/python --no-deps .

# or with pip
/usr/bin/python3.12 -m venv ~/.venvs/kefit
~/.venvs/kefit/bin/pip install --no-deps -r requirements.txt
~/.venvs/kefit/bin/pip install --no-deps .

# either way: make the system MDSplus package importable
echo /usr/local/mdsplus/python > ~/.venvs/kefit/lib/python3.12/site-packages/mdsplus_system.pth
```

Notes:

- **Pinned versions.** `requirements.txt` holds the exact versions the pipeline was validated
  with, and `pyproject.toml` pins the direct dependencies to the same versions. Upgrading a
  package can change results.
- **eqtools** is installed from `wheels/eqtools-1.5.0-cp312-cp312-linux_x86_64.whl`: the
  eqtools 1.5.0 source package on PyPI does not build (it lacks `_tricub.h`). The wheel is for
  Python 3.12 on x86-64 Linux.
- **MDSplus** is deliberately not a pip dependency: it must match the system MDSplus libraries.

The installation provides these commands:

| command | what it does |
|---|---|
| `kefit-run` | the pipeline: k-files, EFIT fits, figures, summaries |
| `kefit-timeseries` | time-series plot combining all runs of a shot (each `--time-range` run also makes its own) |
| `kefit-sequence` | frame-to-frame stability analysis of a run over consecutive TS frames |
| `kefit-backup` | make permanent backups of the EFIT21/EFIT01 trees of shots (read-only), and verify them |
| `kefit-check-kfile` | safety check of EFIT k-files |

---

## Where the output goes

Everything is written under one **base folder**, chosen in this order:

1. `--base-dir DIR` on the command line;
2. the environment variable `KEFIT_BASE_DIR`;
3. the current working directory.

| folder | content |
|---|---|
| `output/<shot>/[<subdir>/]` | the products: kinetic and magnetics-only g- and a-files, k-files, figures, summaries, sorted into `plots/`, `eqdsk/` and `logs/` |
| `work/<shot>/` | k-files and every EFIT run (all iterations), with logs |
| `data/` | caches of the Thomson and ECE data fetched from MDS+ (safe to delete) |
| `backup/` | read-only copies of the EFIT21/EFIT01 trees (about 100 MB per shot), deleted after each run unless kept (see below) |

A convenient setup is one base folder per project, for example:

```bash
export KEFIT_BASE_DIR=/my/scratch/kefit_runs
```

`output/` is self-contained: it holds everything the figures, `kefit-timeseries` and
`kefit-sequence` need, including the magnetics-only fit of every time. `work/` (all EFIT
iterations and logs, several MB per time) can be deleted once a run is done; keep it only if
you want to inspect individual iterations or EFIT logs.

`backup/` is normally empty after a run: each run backs up the trees of its shot, and deletes
the backup once the final tree check has passed. A backup is kept if the check failed (it is
the evidence), if the run used `--keep-backup`, or if it was made by `kefit-backup`; a kept
backup is reused, and never deleted, by later runs of the same shot (which saves about 30 s
per run). While a run is going, `backup/` also holds small `.lock`, `.temporary` and
`.inuse.<host>.<pid>` files; they let several runs of one shot share a backup, and the last one
to finish deletes it. Delete kept backups by hand when you no longer need them (they are
read-only, so use `rm -f`).

---

## Examples

All examples assume the environment is active (`source ~/.venvs/kefit/bin/activate`) and
`KEFIT_BASE_DIR` is set, or that you run them from the folder where output should go.

**Single times at flat-top:**

```bash
kefit-run --shot 1140701023 --times 0.96 1.0 1.04
#   -> output/1140701023/: per time eqdsk/gEQDSK_kEFIT_1140701023_00960, plots/final_1140701023_00960.pdf
#      (kinetic vs magnetics-only vs EFIT21), ...
```

Every time gets its own validation figure `final_<tag>.pdf`. A time-series plot of the run,
`timeseries_<shot>_<first ms>-<last ms>.pdf` (and `.txt`), is made with `--time-range`; add
`--timeseries` to get one for a `--times` run too.

**Ramp-down** (sparse L-mode edge Thomson data: always use the edge model):

```bash
kefit-run --shot 1140701023 --times 1.76 1.8 1.84 --edge-model on
```

**A time series** from START to END every DT, here 50 flat-top times, 4 at a time. The run
ends with the time-series plot of β_p, β_N, li, q0, q95, ... against the magnetics-only fits
and EFIT21:

```bash
kefit-run --shot 1120207008 --time-range 0.55 1.53 0.02 --ts-scale-tci --jobs 4
#   -> output/1120207008/plots/timeseries_1120207008_00550-01530.pdf (numbers: logs/, same name .txt),
#      plus every time's files
```

**Combining runs** into one time series (several runs of a shot, times added later, or
re-plotting existing output) is what `kefit-timeseries` is for; it writes
`timeseries_<shot>.pdf`:

```bash
kefit-run --shot 1120207008 --times 1.10 1.20        # add two more times to output/1120207008/
kefit-timeseries --shot 1120207008                     # one plot of every time in output/1120207008/
```

**A whole discharge,** as three runs (ramp-up, flat-top, ramp-down), so that each phase gets its
own edge-model decision, followed by the time-series plot:

```bash
kefit-run --shot 1120207008 --time-range 0.10 0.46 0.04 --ts-scale-tci --jobs 2 --out-subdir timeseries/rampup
kefit-run --shot 1120207008 --time-range 0.55 1.53 0.02 --ts-scale-tci --jobs 4 --out-subdir timeseries/flattop
kefit-run --shot 1120207008 --time-range 1.56 1.80 0.03 --ts-scale-tci --jobs 2 --out-subdir timeseries/rampdown \
          --edge-model on
kefit-timeseries --shot 1120207008
#   -> each run makes its own plot in its part folder; this makes
#      output/1120207008/timeseries/plots/timeseries_1120207008.pdf with all three parts
```

Run these one after another (or with different `--work-subdir`, see below): two runs of the
same shot must not share a work folder at the same time.

**Frame-to-frame stability** of a window of consecutive Thomson frames (100 Hz Thomson, so
DT = 0.01 s puts every time on its own frame):

```bash
kefit-run --shot 1120927010 --time-range 0.95 1.05 0.01 --jobs 4
kefit-sequence --shot 1120927010
#   -> output/1120927010/plots/sequence_1120927010.pdf and logs/sequence_stats_1120927010.txt
```

**Which runs the analysis tools read.** Both read the summaries that `kefit-run` writes, from
the same base folder:

| | default | with an option |
|---|---|---|
| `kefit-timeseries` | `output/<shot>/timeseries/` and its subfolders, if that folder exists; otherwise the runs directly in `output/<shot>/` | `--folder F`: `output/<shot>/F/` and its subfolders |
| `kefit-sequence` | `output/<shot>/sequence/`, if it exists; otherwise the runs directly in `output/<shot>/` | `--subdir S`: `output/<shot>/S/` |

The results are written into `plots/` and `logs/` of the folder that was read. Runs kept in other subfolders (from
`--out-subdir`, e.g. tests of other settings) are never mixed in by default. To compare
settings, give each its own `--out-subdir` and point the tool at it, e.g.
`kefit-run ... --out-subdir scaled --ts-scale-tci` then `kefit-timeseries --shot X --folder scaled`.

**Thomson calibration options** (see [below](#time-series-and-the-thomson-calibration)):

```bash
# scale each frame's TS density to the interferometer
kefit-run --shot 1110316020 --times 0.927 0.944 --ts-scale-tci
# or use only TS frames that agree with the interferometer to within 10 %
kefit-run --shot 1110316020 --time-range 0.91 1.09 0.0167 --ts-frames agree --ts-tci-range 0.9 1.1
```

**Output somewhere else, without changing the environment:**

```bash
kefit-run --shot 1120906030 --times 1.0 --base-dir /my/other/folder
```

**Long runs in the background** (IDL sessions in the foreground can be killed when a terminal
closes):

```bash
nohup kefit-run --shot 1120207008 --time-range 0.55 1.53 0.02 --jobs 4 > run.log 2>&1 &
```

**What is printed.** By default (`--quiet`) only warnings, the result, the MDS+ check and the
progress bars. The numbers of every time are in `logs/summary.txt`. `--verbose` (or `-v`) also
prints the details of every step: Thomson frames, each EFIT iteration, the edge-model decision,
and every file written. It is useful for a log file or when something looks wrong:

```bash
kefit-run --shot 1120207008 --time-range 0.55 1.53 0.02 --jobs 4 --verbose
```

Progress bars (one per step: tree backup, k-files, EFIT fits, output files) are only drawn on a
terminal, never in a log file.

**Rerunning** after changing settings: k-files are reused automatically. `--rerun` deletes the
earlier EFIT runs of those times first; different settings already go to different run folders.

**Checking or backing up by hand:**

```bash
kefit-backup 1120207008 1140815006               # permanent backup if needed, then verify
kefit-check-kfile $KEFIT_BASE_DIR/work/1120207008/kfiles/qx*
```

**Run time.** Measured on a shared C-Mod workstation, one job (`--jobs 1`), shot 1120906030:

| | wall time |
|---|---|
| fixed cost per run (network check, MDS+ reads, tree check, plots) | about 15 s |
| per time, k-files not yet made (IDL step included) | about 12–15 s |
| per time, k-files already made (a rerun with other settings) | a few s |
| each extra EFIT iteration (edge model, slow convergence; at most 16 EFIT runs per time) | about 0.5 s |
| backup of EFIT21/EFIT01 (about 100 MB), unless a kept backup exists | about 30 s |

So a single time takes about 30 s from scratch, and 50 times about 10–15 minutes on one core.
`--jobs N` divides the per-time part by up to N. Each job uses about one core (IDL briefly uses
a little more), so keep N at or below the number of free cores; on a busy machine the times
above grow.

---

## Command-line options

`kefit-run` (also available as `python run_kefit_pipeline.py` in the source folder):

| option | default | meaning |
|---|---|---|
| `--shot SHOT` | required | C-Mod shot number |
| `--times T [T ...]` | one of these two | times in s |
| `--time-range START END DT` | is required | times START, START+DT, ..., END in s |
| `--timeseries` | off | also make the time-series plot of a `--times` run (always made with `--time-range`) |
| `--base-dir DIR` | `$KEFIT_BASE_DIR`, else `.` | base folder for all output |
| `--jobs N` | 1 | times processed in parallel (IDL k-files and EFIT fits) |
| `--edge-model [off\|on\|auto]` | auto | monotone edge model beyond ψ_m: `on` always (`--edge-model` alone means `on`), `off` never, `auto` decides for each time: used where the plain fit has p rising outward by more than 1 kPa, unless the model misses the Thomson points it replaces |
| `--psi-m PSI` | 0.5 | where the edge model starts (ψ_N) |
| `--q1-weight W` | 1 | weight of the q = 1 constraint (EFIT's FWTXXQ) |
| `--ts-scale-tci` | off | scale each frame's TS pressure (and errors) by TCI/TS, i.e. calibrate the TS density to the interferometer |
| `--ts-frames [nearest\|agree]` | nearest | `agree`: move each time to the nearest TS frame (within 2 frames) whose TS/TCI is inside `--ts-tci-range`; times without one, and duplicates, are dropped |
| `--ts-tci-range LO HI` | 0.8 1.2 | accepted TS/TCI band (warnings and `--ts-frames agree`) |
| `--out-subdir SUB` | none | write the products to `output/<shot>/SUB/` |
| `--work-subdir SUB` | none | use `work/<shot>/SUB/`; lets several runs of the **same shot** go at once |
| `--rerun` | off | delete earlier EFIT runs of these times first (k-files are kept) |
| `--keep-backup` | off | keep the EFIT21/EFIT01 backup of the shot after the final check (by default it is deleted once the check has passed) |
| `-q`, `--quiet` | on | print only warnings, changes to the requested times, the result and the progress bars |
| `-v`, `--verbose` | off | print the details of every step and time as well |

Settings without a command-line option (spline knots, tolerances, thresholds) are in
`kefit/config.py`.

---

## What the pipeline does

For one shot and a list of times:

0. **Safety.** Checks that EFIT can be run with no network (`unshare` or `bwrap`, verified), and backs up the EFIT21 and
   EFIT01 trees of the shot (read-only) unless `backup/` already has them.
1. **k-files (IDL), one IDL call per time.** EFIT in mode −5 writes the base k-file
   `k<shot>.<ms>` with EFIT21's settings. `run_efitkts` with `/realr` adds the Thomson pressure
   (p = 2 n_e T_e, i.e. T_i = T_e, n_i = n_e) as `qx<shot>.<ms>`, with the TS points given as
   (R, Z) so that EFIT maps them onto its own flux surfaces. One call per time matters:
   `get_ts_pressure` median-filters across the requested times when given 3 or more.
2. **Thomson check.** For each time, compares the TS line-integrated density with the
   interferometer (TCI), warns if the ratio is outside 0.8–1.2, and optionally rescales or
   moves to another frame.
3. **Sawteeth (ECE).** Detects crashes on the ECE channel nearest the magnetic axis (GPC), and
   finds the inversion radius R_inv (at Z = 0) as the zero crossing of ΔT_e/T_e across the
   crashes within ±20 ms, using GPC and GPC2.
4. **Fits, per time** (in parallel with `--jobs`): a magnetics-only EFIT (reference, and starting
   geometry), then the kinetic fit, iterated until q = 1 sits at R_inv in the fit's own
   geometry; then, if the edge model applies, a second iterated stage with it.
5. **Outputs** and warnings (see [Outputs](#outputs)).
6. **Tree check.** EFIT21/EFIT01 are compared with the backup, always, also after an error.
   If the check passes, the backup is deleted (unless `--keep-backup`); if it fails, it is kept.

---

## Fit choices and the edge model

| setting | value | why |
|---|---|---|
| TS pressure points | dropped (weight 0) if σT_e/T_e > 1 | removes unreliable edge points that drive spurious gradients |
| boundary pressure | extra point p(ψ_N = 1) = 0 ± 0.5 kPa | otherwise the spline lets p(1) float |
| p′ basis | spline, knots [0, .25, .5, .75, .9, 1], tension 20 | smooth p′ with no overshoot; the IDL default (12 knots packed near the edge, for an H-mode pedestal) overfits |
| p′(0) = p′(1) = 0 | fixed at the first and last knot | regular axis; no spurious edge current |
| FF′ | EFIT21's polynomial | unchanged |
| q0 prior | removed when q = 1 is constrained | EFIT21's q0 = 0.95 ± 0.3 prior otherwise sets q0 |
| q = 1 | at ψ_N(R_inv), weight 1 | as `run_efitkts /sawtooth` |
| q = 1 iteration | R_inv re-mapped into each new equilibrium; damped; stops when ψ_N changes by < 0.005 (max 8 EFIT runs) | EFIT's run-to-run jitter in this ψ_N is about 0.003–0.006 |

Without sawteeth (no ECE inversion radius), the fit runs without q = 1 and keeps EFIT21's q0
prior; the pipeline says so.

### The edge model

EFIT cannot impose p ≥ 0 or a monotonically falling pressure. Where the edge Thomson data are
sparse (ramp-down) or scattered, the spline can make bumps or dip below zero. With the edge
model, the TS points beyond ψ_m (default 0.5) get zero weight and are replaced by synthetic
pressure points every 0.05 in ψ_N (error max(5 %, 0.5 kPa)) from

    p(ψ_N) = p_m · ((1 − ψ_N) / (1 − ψ_m))^α,     1.5 ≤ α ≤ 10

- **p_m** is the previous EFIT iteration's pressure at ψ_m, so p is continuous there;
- **α** is fitted to the TS points it replaces (with none, it matches p′ at ψ_m);
- the model is rebuilt every iteration until p_m and α settle;
- it gives p(1) = 0, p′(1) = 0 and a monotonic edge; the core (ψ_N < ψ_m) is still fitted
  directly to Thomson.

**When it is used:**

- `--edge-model on`: always. Recommended in the ramp-down.
- `--edge-model auto` (default): decided **for each time**. The time is first fitted without it.
  If p(ψ_N) then rises outward by more than 1 kPa, the edge model is tried, and kept only if it
  still describes the Thomson points it replaces (χ² per point up to 4). If it misses them, as it
  does with a pedestal, the plain fit is kept and its pressure bump is reported as a warning.
  (Exception: if the plain fit has p < −1 kPa, the edge model is used anyway.)
- `--edge-model off`: never.

`summary_<tag>.json` records the setting (`edge_mode`) and whether the edge stage was used
(`edge_model`).

`edge_misfit` is the χ² per replaced Thomson point (empty if the model was not tried), and the
time-series plot marks the times that used the model.

**It cannot make a pedestal.** With α ≥ 1.5 the model always falls smoothly towards the edge. At a
flat-top pedestal the Thomson points lie several times above it, α sits at its 1.5 floor and the
points no longer have any influence. So do not use `on` for such times: edge p, p′ and edge
current would be wrong, although q0 and q95 hardly change. In `final_<tag>.pdf` the points it
replaced are open circles; if they lie well above the curve, the model does not fit.

**Thomson points in `final_<tag>.pdf`:** filled circles are fitted by EFIT itself; open circles
("edge model fit") only set the α of the edge model, and have weight 0 in EFIT; crosses are not
used at all (σT_e/T_e > 1, or outside the last closed flux surface). The legend gives α, with
"at limit" when it reached 1.5 or 10: the model then could not follow the open circles.

**One model for a whole series.** With `auto`, neighbouring times can be fitted with and without
the model, which adds some frame-to-frame jitter. For a study of small changes from frame to
frame, use `on` or `off` for all times. (Until 21 Dec 2026 `auto` applied the edge model to all
times of a run if any one needed it; flat-top results from then are worth redoing.)

---

## Time series and the Thomson calibration

Tests over consecutive Thomson frames on ten shots (2011–2016) found three sources of
frame-to-frame scatter in the kinetic fit:

1. **Alternating TS laser calibration.** On many 2011–2014 shots, alternate TS frames disagree
   with the interferometer: by about 20 % on 2011 shots, 6–12 % on 2012 shots, and up to 40 %.
   This shows as a zig-zag between frames (±0.05 in β_p, tens of kPa in p0).
   `--ts-scale-tci` removes most of it; `--ts-frames agree` also works but drops frames. The
   2016 shots tested (50 Hz Thomson) showed no alternation.
2. **Sawtooth phase.** Thomson samples each sawtooth cycle at an arbitrary phase, and the fitted
   central pressure follows the phase. A single frame is a pre- or post-crash snapshot; to
   characterise a period, look at several frames.
3. **q0 is weakly determined.** It varies by up to about 0.1 between frames and follows the
   pressure shape. Only the location of q = 1 is constrained.

**Recommended for time series:** `--ts-scale-tci` with the default `--edge-model auto`, run
separately for ramp-up, flat-top and ramp-down (`--edge-model on` for the ramp-down), then
`kefit-timeseries`.

**Early ramp-up.** Magnetics-only EFITs (including the stored ANALYSIS, EFIT01/20/21 trees)
can give negative β_p and β_N in the first ~0.15 s, compensated by too high an li: from the
external magnetics, mainly β_p + li/2 is determined. The kinetic fit stays positive there, at
the cost of a somewhat higher magnetic χ².

---

## Outputs

In `output/<shot>/` (or `output/<shot>/<subdir>/`). `<tag>` = `<shot>_<ms, 5 digits>`, for example
`1140701023_01800`.

```
output/<shot>/
    plots/    all figures (.pdf)
    eqdsk/    g-files, a-files, k-files
    logs/     summaries and number tables (.json, .txt)
```

Outputs made before 21 December 2026 have all files directly in `output/<shot>/`. The analysis
tools read both; if a time is there in both forms, they take the new one. (The EFIT and IDL logs
themselves are in `work/<shot>/`.)

| file | content |
|---|---|
| **`eqdsk/`** | |
| `gEQDSK_kEFIT_<tag>` | **the equilibrium** (EFIT g-file, 65×65) |
| `aEQDSK_kEFIT_<tag>` | EFIT a-file: global quantities, fitted coil currents |
| `gEQDSK_mag_<tag>`, `aEQDSK_mag_<tag>` | the **magnetics-only** fit of the same time (offline EFIT with EFIT21's settings), for comparison |
| `kfile_kEFIT_<tag>` | the exact EFIT input (k-file) of the final run, for reproducibility |
| **`plots/`** | |
| `final_<tag>.pdf` | validation figure: flux surfaces of EFIT21, the magnetics-only fit and the kinetic fit, with TS positions and R_inv; q; p with the data as fitted; p′; J_φ at Z = 0 |
| `sawtooth_check_<shot>_<ms>-<ms>.pdf` | one per run, if q = 1 was constrained: check of the ECE inversion radius (below) |
| `timeseries_<shot>_<ms>-<ms>.pdf` | one per `--time-range` run (or `--times` with `--timeseries`): the time series of that run (below) |
| **`logs/`** | |
| `summary_<tag>.json` | settings, R_inv, iteration history, quality numbers: χ², β_p, li(1) (EFIT's), li(3) (ITER definition) of the kinetic and magnetics-only fits, q0, ψ_N(q=1), q95, q(R_inv), pressure χ²/point, minimum p, monotonicity, EFIT flags |
| `summary.txt` | one line per time, appended by each run (failed and skipped times are listed too) |
| `timeseries_<shot>_<ms>-<ms>.txt` | the numbers of the time-series plot |

The g-file is named `gEQDSK_kEFIT_…` rather than `kEQDSK_…` because on C-Mod "KEQDSK" already
names an EFIT namelist switch and the MDS+ node holding k-files.

**The sawtooth check** (`sawtooth_check_*.pdf`) shows that R_inv, and so the q = 1 constraint,
is sensible:

- **Top:** ΔT_e/T_e of every low-field-side ECE channel across each crash, at the channel's R
  (one column of dots per crash; blue where T_e drops, red where it rises). Overlaid: R_inv
  every few ms (black line), the EFIT21 axis, the R_inv used (★) and the kinetic fit's R(q=1)
  at Z = 0 (◇). The ◇ should sit on the ★, and the ★ on the blue/red boundary.
- **Middle:** raw GPC traces just inside and outside R_inv around the middle time.
- **Bottom:** ΔT_e/T_e against R for the crashes used at each time.

Look out for: no clear blue/red boundary; R_inv jumping (for example near a disruption); ◇
away from ★ (q = 1 not met).

**Time series** (made by `--time-range` runs as `timeseries_<shot>_<ms>-<ms>.pdf`, and by
`kefit-timeseries` as `timeseries_<shot>.pdf` in the folder it read), with Ip and ICRF power, β_p, β_N,
li(3), li(1), q0, q95, R(q=1) against R_inv, p0, χ², and the Thomson scale factor, for the
kinetic fit, the magnetics-only rerun and EFIT21; `timeseries_<shot>.txt` with the numbers.

**Sequence statistics** (`kefit-sequence`, written into the folder it read): `sequence_<shot>.pdf` and
`sequence_stats_<shot>.txt` with the frame-to-frame jitter of each quantity (kinetic and
magnetics-only), the even − odd TS frame offset, and every frame's p(ψ_N) and q(ψ_N).

---

## Warnings and troubleshooting

| message | meaning / what to do |
|---|---|
| `TS/TCI = … <-- WARNING` | the TS density of that frame disagrees with the interferometer: use `--ts-scale-tci` or `--ts-frames agree` |
| `no valid TS/TCI ratio … NOT scaled` | too few TS points or no interferometer data at that time (early ramp-up, just before a disruption) |
| `pressure not monotonic (rises by … kPa)` | use `--edge-model on` |
| `negative pressure` | small negative values (≈ −0.1 kPa) come from spline ripple near the edge |
| `q at the inversion radius is …` | q = 1 is a soft constraint; where core q is very flat it is not met exactly |
| `edge model … not converged` / `q = 1 location not converged` | the iteration hit 8 EFIT runs; the result is the last run. Check the `final_` figure |
| `no sawtooth crashes detected` | the fit runs without q = 1 (common at low field, where the ECE does not see the core) |
| `t = … s skipped, outside the plasma` / `no valid core Thomson data` | nothing to fit at that time (before breakdown, after the plasma ended, or no laser pulse); the other times are run, and it is listed as SKIPPED in `summary.txt` |
| `t = … s skipped, EFIT failed` | EFIT produced no equilibrium (e.g. "Problem in Decomposition" in `work/…/logfile`); the other times are kept and the failure is listed in `summary.txt` |
| `EFIT flags #20/#21` in the summary | EFIT's own consistency warnings; they also appear in EFIT21's slices |
| `MDS+ CHECK FAILED` | see [MDS+ safety](#mds-safety): stop and investigate |
| `ABORT: cannot open the EFIT21 tree ... (TreeNOPATH)` | the MDS+ tree paths are not set in this shell: use a login shell, or `source /etc/profile.d/mdsplus.sh` |
| `ABORT: none of unshare -rn, unshare -Un, bwrap ... isolates the network` | no unprivileged way to run EFIT offline on this machine: use another machine, or ask the administrators to allow user namespaces for `unshare` |
| `IDL did not produce ...k-file` | see `work/<shot>/kfiles/idl_console_<ms>.log`; "Error opening file" for `.../wolfe/...` means the original routines were not found (set `KEFIT_WOLFE_DIR`) |
| `setup_venv.sh`: `No interpreter found for path /usr/bin/python3.12` | old version of the script; the current one falls back to a uv-managed Python 3.12 |

---

## MDS+ safety

- MDS+ is only **read**: EFIT21 settings, Thomson, ECE, the interferometer, Ip, B_t, ICRF.
- The IDL step only writes k-files, using local copies of the IDL routines (`kefit/idl`) in
  which every tree-writing path is disabled (`/RUNEFIT` and EFIT mode 2 refused, MDSOUT forced
  to 0).
- Every EFIT run is offline: the k-file checker must pass (every MDSOUT = 0, Green tables from
  local files with MDSGREEN = 0), and EFIT runs in a namespace with no network (`unshare` or
  `bwrap`, verified at the start of each run).
- If a tree cannot be backed up (anything other than "this shot has no such tree"), the run
  stops before doing anything else.
- **Backup and check.** Each run first backs up the EFIT21 and EFIT01 trees of the shot into
  `backup/<tree>_<shot>.pkl` (read-only files), unless a backup exists. At the end of the run,
  also after an error, every saved record is compared byte for byte with the live tree, and
  nodes that gained data are flagged. A clean run prints `MDS+ check … OK`; any difference
  prints `MDS+ CHECK FAILED` with the nodes, and the exit code is 2. After a successful check
  the backup made by the run is deleted (about 100 MB per shot, so `backup/` does not grow
  unnoticed); `--keep-backup` keeps it, and a failed check always keeps it. `kefit-backup
  SHOT` makes a permanent backup and runs the check by hand.

---

## Limitations

- **Total pressure = 2 p_e** (T_i = T_e, Z_eff = 1). Z_eff > 1 or T_i < T_e would lower the
  kinetic pressure; not tested.
- **No fast-ion pressure:** with ICRF heating the magnetics include a fast-ion contribution that
  the Thomson pressure does not.
- **R_inv** is uncertain by about ±1 cm (ECE channel spacing 2–2.7 cm, cold-resonance
  positions). At some field values only part of the ECE system views the low-field side.
- **p′ has corners at the knots** (tension 20), and so, mildly, does J_φ.
- **The edge model** is a power law; see the caveat above for pedestal-like flat-top edges.
- Tested on shots from 2011, 2012, 2014 and 2016, at flat-top, ramp-up and ramp-down.

---

## Package layout

| path | role |
|---|---|
| `kefit/cli.py` | `kefit-run`: the pipeline |
| `kefit/config.py` | paths (package files and the base folder) and all default settings |
| `kefit/kfiles.py` | IDL k-file generation and checks |
| `kefit/efit.py` | offline EFIT runs (safety layers), g/a-file readers, li(3) |
| `kefit/kinetic.py` | pressure data, edge model, q = 1 iteration, quality numbers |
| `kefit/thomson.py` | TS frame vs interferometer: check, frame choice, scaling |
| `kefit/sawtooth.py` | ECE crash detection and inversion radius |
| `kefit/plots.py` | `final_` and `sawtooth_check_` figures |
| `kefit/timeseries.py` | `kefit-timeseries` |
| `kefit/sequence.py` | `kefit-sequence` |
| `kefit/backup.py` | `kefit-backup`: backup and check of EFIT21/EFIT01 (read-only), and the deletion of a run's backup |
| `kefit/checker.py` | `kefit-check-kfile`: k-file safety checker |
| `kefit/namelist.py` | k-file namelist reading and appending |
| `kefit/eqtools_ext.py` | eqtools class that reads the EFITxx trees |
| `kefit/mds.py` | MDS+ connection helper |
| `kefit/console.py` | console output: `--quiet` and the progress bars |
| `kefit/idl/` | local, safety-patched copies of `run_efitkts.pro` and helpers; `run_kefit.pro`; `setup_kefit.pro` (template) |
| `kefit/lib/`, `kefit/green_local/` | libgfortran.so.4 for the EFIT binary; local Green-table folder |
| `pyproject.toml`, `requirements.txt`, `wheels/`, `setup_venv.sh` | packaging and installation |
| `run_kefit_pipeline.py` | `kefit-run` without installing (`python run_kefit_pipeline.py …` in this folder) |
| `docs/WORKFLOW.md` | how the fit works |
| `docs/development_notes.md` | development record (tests behind the defaults) |
