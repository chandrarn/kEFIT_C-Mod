> **Historical development record (Dec 2026).** These notes document how the pipeline was
> developed and tested, in phases, for the original project. File, script and folder names in
> them refer to the layout at that time (e.g. `run_kefit_pipeline.py`, `idl/`, `notes_run_efitkts.md`);
> the current package is described in `README_kEFIT.md` and `docs/WORKFLOW.md`.

> **2026-12-14:** the development scripts (`phase2_*.py` … `phase8_*.py`) and their output
> directories (`phase2/` … `phase8/`, `runs/`) named below have been deleted. The workflow they
> developed is now `run_kefit_pipeline.py` + `kefit/` (see `README_kEFIT.md` and section 16).

# Notes: how C-Mod `run_efitkts.pro` builds a kinetic EFIT

Phase 1 of the kEFIT project, written 2026-12-11. Sources:
- "Kinetic and non-automatic EFIT Usage at C-Mod" section of the wiki (https://cmodwiki.psfc.mit.edu/index.php/EFIT; a saved copy was used during development and is not in the repository)
- `/usr/local/cmod/codes/efit/doc/{usage.txt, efit.hlp}`
- the IDL code in `/mnt/home/wolfe/idl/run_efit/`

Line numbers below refer to the original files in that directory.

Nothing has been run against MDS+ or EFIT yet.

## 1. What the wiki says

- Kinetic EFITs use **mode 2**, where everything comes in through a k-file (KEQDSK), one file per time slice. The k-file is first made with **mode 5/-5** (`-5` takes the solution settings from an MDS+ tree), then edited to add the pressure data.
- Compared with magnetics-only fits, the main change is the shape of P′: **splines with knots** instead of a 2–3 term polynomial. The knots are placed in ψ_N, while Thomson measures in real space. So the mapping has to come from the magnetics-only EFIT first, and the wiki notes that "the discrepancies introduced, particularly when modeling of the pedestal is considered, are not negligible".
- `run_efitkts` "**has not been used for awhile and probably no longer functions correctly in its present form**", because the diagnostic node structure and `!path` have changed. The wiki says it should be adapted.
- The separatrix can drift inwards, which drops Thomson points. Option `/FIXBDR` pins one boundary point at the edge Thomson Te = 50 eV location.
- Tree assignments: **EFIT01 = semi-automatic Fast EFIT**, which is where `run_efitkts` writes by default. EFIT02–05 belonged to Wolfe and EFIT06–09 to the Thomson group. The Linux model files for EFIT01–20 are symlinks to one shared file and "MUST NOT BE CHANGED".

## 2. Program flow (`run_efitkts.pro`)

| Step | Lines | What happens | MDS+ |
|---|---|---|---|
| Defaults | 266–341 | `tree='analysis'`, `newtree='efit01'`, `svdtol=5e-5`, `sigpr=[-0.05,1000.]`, `tension=5`, `kppfnc=6` (spline P′), `kfffnc=0` (polynomial FF′), `mode5=-5` | – |
| Times | 343–365 | Times are in seconds and converted to integer ms. With more than 2 evenly spaced times they are treated as a uniform sequence | read |
| Base k-files | 372–377 | `spawn_efitk` writes a shell script and runs `efit… mode -5`, with settings from `tree`. This gives `k<shot>.<ms>` files | read (assumed; will check) |
| Magnetics mapping | 404–417 | Reads `\efit_rmid`, `volp`, `qpsi`, `fpol`, `sibdry`, `simagx`, `bcentr`, `cpasma`, … from `tree` | read |
| Thomson | 421–426 | `get_ts_pressure` (section 3) | read |
| Ti0 | 514–521 | Neutron-derived central Ti from `\particles::…:ion_temp`, if present | read |
| Pressure per slice | 692–735 | Total pressure built from pₑ (section 4) | – |
| Knots and weights | 784–835 | P′ knots and `FWTPRE` (section 5) | – |
| Namelist | 838–880 | Builds the IN1 structure. **Original: `mdsout:1, keqdsk:-1, mds_tree:newtree`** | – |
| Write k-file | 994 | `edit_kfile` copies `k…` to `kx…` (default `key='q'`, so `newkey='qx'`), adding IN1/INWANT/EDAT lines | – |
| `/RUNEFIT` | 1000–1036 | Creates the pulse if missing (`mdstcl`), runs mode 2 (which **writes to the tree**), then `mdsput` to `\TOP:COMMENTS` | **WRITE** |

**Defaults for our planned run** (no `/johm`, `/kedge`, `/fspline`, `/tail` or `/sawtooth`):
- P′ is a tension spline (`kppfnc=6`, `pptens=5`) with knots `[0, 0.3, 0.91, 0.92, …, 0.99, 1.0]`: 12 knots, so `kppcur=24`.
- FF′ keeps whatever the mode -5 k-file inherits from `tree`.
- No current-profile constraint.

## 3. How the Thomson data is used (`get_ts_pressure.pro`)

For our shots (2012 and 2014, after 1070807001):
- Core data: `\yag_new.results.profiles:{te_rz, ne_rz, te_err, ne_err, r_mid_t}`.
- Edge data: `.yag_edgets.results:{te, ne, rmid}`, `.yag_edgets.data:fiber_z`, `\ts_te_err`, `\ts_ne_err`.
- The old core system (`.yag.results.global…`) and its density "fudge" factors are skipped.

Steps for each requested time:
1. **Time selection.** The nearest Thomson time to each requested time is used (lines 79–83). For these shots Thomson runs at 100 Hz (10 ms frames), so the offset is at most 5 ms; for our four times it is 0 ms. The k-file keeps the requested time.
2. **Median filter (core only).** The code calls `median(x, 3, dim=2)` and comments that it removes "channel drop-outs" (lines 140–143). IDL ignores `dim` when a width is given. I tested this: the result is identical to `median(x,3)`. So the call is a **2-D 3×3 median over (requested times × core channels)**, and:
   - it only runs if **3 or more times are requested**. With our 2 times per shot it does nothing;
   - when it runs, each profile is mixed with its neighbouring *requested* times, however far apart they are;
   - the first and last requested times, and the first and last channel, are never filtered;
   - edge Thomson is never median filtered.
3. **Validity checks:**
   - core: keep channels with `Te>0` and `ne>0` (lines 216–219). The comment says the error-bar checks were removed because zero error bars caused problems;
   - core: if every `ne` error is 0, set the error to `max(ne/2, 1e19)`;
   - combined profile: drop points with zero, NaN or Inf in `ne`, `Te`, their errors, or `rmid` (lines 286–290).
4. **Known-bad edge channels.** `bad_edge_chan=[5,7,8,9]` is set **only** for listed 2010–11 shot ranges. The channels are not removed: their error bars are inflated (σTe = 2 keV, σne = 2·ne). **Neither of our shots is covered.** The keyword can be passed in by hand (`_extra`).
5. **Mapping.** Points are sorted by `rmid`. ψ_N comes from spline interpolation of `\efit_rmid` at the nearest EFIT time in `tree`. If `rmid=-1`, it is recomputed with `efit_rz2rmid`.
6. **Pressure:** `pₑ = e·nₑ·Tₑ`, with `σ = e·√((nₑσT)² + (TₑσN)²)`.
7. **Te = 50 eV point.** `zsep50` comes from `find50` with an artificially small `σTe = Te/20+10`. It is only used by `/FIXBDR`.

**No time-domain filtering, outlier rejection or χ²-based channel removal is done.** Points outside ψ_N = 1 are dropped except the first one (run_efitkts lines 698–700), so a noisy SOL point can still get in.

## 4. Total pressure (run_efitkts lines 714–733)

The pressure fed to EFIT is `p = factor · pₑ`, where:
- `cp = 1 + Ti0/Te0` if the neutron Ti0 exists, otherwise `cp = 2`;
- `factor = 2 + (cp−2)·τ_ei/τ_ei(core)`. This gives Ti/Te = Ti0/Te0 on axis, relaxing to Ti = Te where the equilibration time is short (the edge);
- by default there is no Zeff dilution (`den_fact = 1`) and no fast-ion tail pressure.

Errors are scaled the same way: `σ = factor · σₑ`.

## 5. What goes in the k-file (per slice)

- `NPRESS`, `PRESSR`, `ZPRESS`, and `RPRESS = −ψ_N`. The negative sign means "flux coordinate". With `/REALR` the real R is used instead.
- `SIGPRE`: by default this is **`[-0.05, 1000.]`, not the Thomson error bars.** `/SIGPR` (i.e. `sigpr=1`) switches to the propagated Thomson σ. The negative-first-element convention is not described in `efit.hlp` or `efitdoc.pdf`. I assume it means "5% relative plus a 1000 Pa floor", but this is **unverified**.
- `FWTPRE = 1` for every point. With `/WEIGHT_DER`, points where `dP/dψ < −3e6` get weight 2.
- `kprfit=1`, `ndokin=1`, `kbetapr=1`, `svdtol1=5e-5`, `condin=1e-6`.
- An `EDAT` namelist holds the raw Thomson profile for reference; EFIT doesn't read it.

## 6. Running it on this machine

Problems found:
1. Every `@` include in `run_efitkts`, `edit_kfile` and `spawn_efitk` points at paths that don't exist: `/home/wolfe/…`, `~wolfe/…`, VMS `user10:[…]` and `cmod$models:[…]`. The files themselves are under `/mnt/home/wolfe/`.
2. `read_arr`/`write_arr` are defined inside `/mnt/home/wolfe/idl/edit_arr.pro`. A different `read_arr.pro` (iScope) is on the default `!path` and would be picked up silently.
3. The default `exe` is a VMS path, so `exe` must always be passed in.
4. `/TAIL`, `/HIREX_TI`, `/JOHM`+`/NEO` (needs `sauter`, `efit_psicont`) and `/SAWTOOTH` need routines that are missing or have broken includes. **We don't use them.**

**Test on mfews03 (2026-12-11).** The `/home/wolfe/...` paths exist there, and the original `edit_kfile.pro` and `spawn_efitk.pro` compile unmodified. The original `run_efitkts.pro` (same file, checksums match) still **fails with 10 compile errors**:
- the VMS includes (`user10:[…]tail_pressure`, `…nustar`, `cmod$models:[…]efit_check`) can't be opened, so `nustar(…,/ion)` and `tail_pressure(…)` are parsed as array subscripts;
- `/usr/local/cmod/idl/GENIE/mlr_functions.pro` has a syntax error under IDL 8.6.

The shared venv also doesn't work there: it is linked to `python3.12`, but mfews03 only has 3.14. Decision: work on mfews-rianc with the local copies below.

What I did (originals untouched; see `idl/`):
- `idl/run_efitkts.pro`, `idl/edit_kfile.pro`, `idl/spawn_efitk.pro` are copies with the `@` lines commented out (marked `KEFIT-LOCAL`).
- **Safety changes in `idl/run_efitkts.pro`:**
  - IN1 now gets `mdsout:0, keqdsk:1`, i.e. no MDS+ output, and ASCII g/a files in the run directory instead;
  - `/RUNEFIT` raises an error, and the original block is wrapped in `if 0`.
- `idl/setup_kefit.pro` is a batch file (`@…/setup_kefit`). It appends wolfe's directories to the **end** of `!path`, so they can't shadow the maintained `/usr/local/cmod/idl` routines, and compiles the order-sensitive files by full path.
- Compile test: everything on the default path resolves to the intended files. Unresolved names belong only to options we don't use, or to legacy VMS branches of the MDSplus IDL library.

## 7. Open questions for later phases

- Does mode -5 only read MDS+? I believe so (the docs say it "generates input files"). Phase 3 will stop before the first EFIT call regardless.
- What does `SIGPRE=[-0.05,1000.]` actually do? There is no EFIT Fortran source under `/usr/local/cmod/codes/efit`, so this has to be checked by experiment: compare a fit against one using `/SIGPR`, or ask someone who knows the C-Mod EFIT build.
- Do `\yag_new…:te_rz` and the `yag_edgets` nodes still have the structure the code assumes, for 2012/2014 shots? (Phase 2)
- Rampdown at 1.7 s / 1.8 s: are any edge or core channels noisy? Should `bad_edge_chan` or `/SIGPR` with `minsig` be used? (Phases 2 and 6)

## 8. Phase 2 results: Thomson data check (read-only)

Script: [phase2_thomson_check.py](phase2_thomson_check.py). Outputs are in [phase2/](phase2/), and a local cache of the MDS+ data is in `data/`.

The script re-implements the `get_ts_pressure` keep/drop rules and the run_efitkts ψ_N ≤ 1 cut, so the plots show exactly which points would go into the k-file.

**Reference EFIT.** EFIT21 is magnetics-only: `KPPFNC=0, KPPCUR=2` (2-term polynomial P′), `KFFFNC=0, KFFCUR=3`, and no pressure fitting. It is on a 1 ms timebase with 33 surfaces. ANALYSIS is on a 20 ms timebase.
- Stock eqtools can't open EFIT21. `CModEFITTree` looks for `\efit21::top.results`, but the data are under `\EFIT21::TOP:EFIT.RESULTS`. [kefit_eq.py](kefit_eq.py) adds a subclass with the correct root.
- **Safety:** EFIT21's stored namelist has `MDSOUT=1, MDS_TREE='efit21', EFIT_ROOT='\efit21::'`. A mode -5 k-file built from EFIT21 inherits these, so running it unmodified in mode 2 would **overwrite EFIT21**. The local run_efitkts appends `mdsout=0` (the last value wins in a namelist), and Phase 4 will refuse any k-file with a non-zero `MDSOUT` anywhere.

**Mapping.** The ψ_N used by run_efitkts (TS `r_mid` → EFIT21 `rmid` table) agrees with a direct eqtools R,Z → ψ_N mapping to better than 0.01 for the points that are used.

**Plasma state at the requested times**

| shot | t [s] | Ip [MA] | dIp/dt [MA/s] | TS points kept / used in k-file (of 13+17 or 12+17) |
|---|---|---|---|---|
| 1120906030 | 1.00 | 0.90 | +0.3 (flat-top) | 29 / 23 |
| 1120906030 | 1.70 | 0.57 | −1.6 (rampdown) | 14 / 12 |
| 1140701023 | 1.00 | 1.01 | +0.1 (flat-top) | 22 / 22 |
| 1140701023 | 1.80 | 0.40 | −2.3 (rampdown) | 17 / 10 |

**Finding 1: in the rampdown, edge Thomson coverage is lost.**
- At 1120906030, 1.7 s: after the IDL cuts, only **one** edge point is left inside ψ_N ≈ 1, and the core stops at ψ_N ≈ 0.77. The surviving edge point has Te = 0.76 ± 1.0 keV at the separatrix, which is unphysical but kept, because only zero or NaN values are rejected.
- At 1140701023, 1.8 s: the two edge points at ψ_N 0.97–1.0 include one at Te = 0.68 ± 0.8 keV, again unphysical.
- So in both rampdown cases the pressure profile from ψ_N ≈ 0.75 to 1 is **essentially unconstrained**, and there's a spurious high-Te edge point. With the default `SIGPRE=[-0.05,1000]` its large Thomson error bar is ignored.
- The overview plots show the number of usable edge points collapsing from about 1.65 s onward (1120906030) and from about 1.75 s onward (1140701023).

**Finding 2: core n_e alternates between even and odd frames (two-laser calibration).**
- Core n_e alternates frame by frame; Te alternates much less.
- Compared with the TCI chord at R = 0.687 m (median TS/TCI over the plasma):
  - **1140701023:** odd frames 0.94, **even frames 0.60**;
  - 1120906030: odd frames 1.00, even frames 1.08.
- All four requested times are odd frames, which agree with TCI: TS/TCI = 0.97, 0.92, 0.95 and 0.80. The 0.80 is at the 1.8 s rampdown, partly because of the missing edge points.
- Consequences:
  - asking for an even frame, e.g. 1.81 s on 1140701023, would give a pressure about 40% too low;
  - the 3×3 median filter in `get_ts_pressure` (used when ≥3 times are requested) would mix the two calibrations;
  - `/co2` in `get_ts_pressure` rescales the core density to match TCI. Its header calls it "broken, needs to be largely re-written" for the new TS system, so it isn't a fix as-is.

**Finding 3: the error bars are reasonable on the flat-top.**
- Within one laser group, the frame-to-frame scatter is comparable to the reported error bars: the median ratio is 0.6–1.1 for Te, ne and pe. These are rough figures, because the comparison frames alternate lasers.
- The "> 3σ from neighbours" flags in the tables are dominated by the even/odd offset, not by single noisy channels.
- At 1120906030, 1.0 s, edge channel 7 (ψ_N 0.98) is −3.2σ in Te.

**Points to decide in Phase 3/6** (no action yet):
- Use `/sigpr`, so EFIT sees the Thomson error bars and down-weights the spurious edge points, possibly together with `minsig`.
- Or drop edge points with σTe/Te > 1 (or set `bad_edge_chan`) at the rampdown times.
- Stay on odd frames, or correct even frames to TCI, if more times are added later.
- Consider `/fixbdr`. It relies on the Te = 50 eV crossing of the edge Thomson profile, which is poorly defined in the rampdown.

**Your correction (2026-12-11) on the rampdown edge:** late in the rampdown the plasma has shrunk away from the wall, so the edge Thomson channels probably *do* resolve the boundary. What Phase 2 showed is that `run_efitkts` drops everything beyond ψ_N = 1 **as mapped by the magnetics-only EFIT21**. If EFIT21 misplaces the shrinking boundary, real edge data is discarded before the kinetic fit sees it.

To do: compare the EFIT21 separatrix crossing on the TS chord with where Te/ne/pe actually fall to SOL levels. Consider `/realr`: pressure points are then given in real R,Z (`RPRESS>0`), so EFIT decides during the fit which points are inside the boundary, instead of a pre-cut on EFIT21's ψ_N.

## 9. Phase 3: generating k-files (done)

**Safety changes to the local IDL copies**
- Every tree-writing line is commented out: the whole `/RUNEFIT` block in `idl/run_efitkts.pro` (prefix `;KEFIT-NOWRITE;`), which held `mdstcl create pulse`, the mode-2 `spawn_efitk` call and `mdsput \TOP:COMMENTS`.
- `idl/spawn_efitk.pro` refuses mode 2.
- `idl/edit_kfile.pro` rewrites any inherited `MDSOUT=…` line in the base k-file to `MDSOUT= 0`.

**EFIT runtime library.** The public binaries (built Jan 2024, "EFITD 65x65d Version 10/08/2014") need `libgfortran.so.4`, which Ubuntu 26.04 lacks.
- `kEFIT/lib/libgfortran.so.4*` was extracted from Ubuntu 18.04's `libgfortran4_7.5.0-3ubuntu1~18.04_amd64.deb`. Its SHA256 `f89b2473…b19fc` matches the bionic-updates/security package index.
- `idl/run_kefit.pro` prepends `kEFIT/lib` to `LD_LIBRARY_PATH` before EFIT is spawned. No system files were changed.

**Bug found and fixed: `find_nml_end` and double-quoted strings.**
- The base k-files from this EFIT use F90 namelists with double-quoted strings (`TABLE_DIR="/usr/local/cmod/codes/efit/green/   ",`). The original `find_nml_end` only recognises `'`, so it took the `/` in that path as the end of IN1. `edit_kfile` then put every kinetic setting *inside the TABLE_DIR string*.
- Effect: EFIT would have ignored the kinetic settings, and the active settings would have been the inherited `MDSOUT=1, MDS_TREE='efit21', EFIT_ROOT='\efit21::'`. A mode-2 run would have written a magnetics-only fit **into EFIT21**.
- Fix: `idl/find_nml_end.pro` (local rewrite) scans character by character and tracks both quote types. `setup_kefit.pro` compiles it in place of the original.
- gfortran test: a namelist variable assigned twice is accepted and **the last value wins**, so appending the kinetic settings after the inherited ones is valid.

**Independent checker:** [kefit_check_kfile.py](kefit_check_kfile.py) (uses f90nml). It FAILS a k-file if:
- any `MDSOUT` anywhere in the file is non-zero;
- the effective `MDSOUT` is non-zero;
- a quoted string contains namelist text;
- or the kinetic constraint is missing or inconsistent.

It flagged all four broken files (effective `MDSOUT=1`, no `KPRFIT`/`NPRESS`). All four regenerated files **pass**.

**Run command** (IDL):
```
@/mnt/home/rianc/Documents/kEFIT/idl/setup_kefit
run_kefit, 1120906030, [1.0, 1.7]
run_kefit, 1140701023, [1.0, 1.8]
```
Wrapper settings: `tree='efit21'`, `exe=efitd6565d` (65×65), `mode5=-5`, `/sigpr`, output in `runs/<shot>/`.
- Files: `k<shot>.<ms>` = mode -5 base k-file; `qx<shot>.<ms>` = kinetic k-file.
- EFIT mode -5 reported "Error getting data" for `DENR0` and `BP16/20/24/25/27/28_GHK`. These are among the 14 probes with `FWTMP2=0`, so they don't affect the fit.

**What the kinetic k-files contain**

| file | NPRESS | P′ | FF′ | SIGPRE |
|---|---|---|---|---|
| qx1120906030.01000 | 23 | spline, 12 knots `[0,.3,.91….99,1]`, tension 5, KPPCUR=24 | polynomial, 3 terms (inherited) | TS-propagated (`/sigpr`) |
| qx1120906030.01700 | 12 | same | same | same |
| qx1140701023.01000 | 22 | same | same | same |
| qx1140701023.01800 | 10 | same | same | same |

Points to remember:
- **Only P′ changes; FF′ is still the 3-term polynomial from EFIT21.**
- Inherited `FWTQA=1, QVFIT=0.95, ERRORQ=0.3`: **both EFIT21 and the kinetic EFIT pull q on axis towards 0.95.** q₀ is therefore not a free result in either; keep this in mind for the q-profile comparison.
- Pressure fed to EFIT = `factor·pₑ`, with Ti from the neutron Ti0 (e.g. Ti/Te ≈ 1.14 on axis at 1120906030, 1.7 s). No fast-ion term.

**Boundary in the rampdown (your point, checked with data)**
- At 1.0 s the edge TS chords (z = 0.23–0.33 m) span ψ_N ≈ 0.76–1.0, i.e. the pedestal.
- At 1.7–1.8 s the plasma has shrunk, and the same chords map to ψ_N ≈ 0.93–1.19. Their valid fits are almost all scrape-off-layer temperatures (Te ≈ 1–50 eV, ne ≈ 0.2–1×10²⁰).
- On the lower side, core chords at z = −0.23 and −0.25 return no signal.
- So the boundary **is bracketed**: hot core points (Te ≈ 100–170 eV at ψ_N ≈ 0.73–0.77) inside, cold edge points outside. This is consistent with EFIT21's boundary, so its ψ_N = 1 cut is not removing hot plasma data here.
- There are **no good points between ψ_N ≈ 0.75 and the boundary**. The one or two kept there are bad fits: Te = 752 ± 995 eV (1120906030, 1.7 s) and 676 ± 824 eV (1140701023, 1.8 s). With `/sigpr` they carry little weight (σ ≈ 7–8 kPa against p ≈ 5–6 kPa); with the default `SIGPRE=[-0.05,1000]` they would not.
- The SOL points are cut by run_efitkts, except the first one outside ψ_N = 1. Per the wiki, EFIT ignores points outside its own separatrix anyway, so `/realr` would not turn them into a constraint. It would only let EFIT decide which points are inside.
- Edge TS on 1120906030 also alternates: odd frames (including 1.70 s) have almost no valid edge fits late in the shot, even frames have about 8.

## 10. Before Phase 4: safety review and backup

**How EFIT could reach MDS+.** The binary uses the MDSplus thin client (`mdsconnect`/`mdsopen`/`mdsput`). It also contains `STORE_KFILE`, which writes the input k-files to `\TOP.NAMELISTS:KEQDSKS` (see the wiki). I can't confirm from the binary that `STORE_KFILE` is only called when `MDSOUT=1`, so `MDSOUT=0` alone is not treated as a guarantee.

**Safety layers for the mode-2 runs**
1. `MDSOUT=0` at every occurrence in every k-file on disk:
   - kinetic `qx*` files: `edit_kfile` rewrites the inherited line, and `run_efitkts` appends `MDSOUT=0`;
   - base `k*` files: `run_kefit` now rewrites them after generation, and the existing ones were fixed by hand.
2. `kefit_check_kfile.py` must pass before any run.
3. **Run EFIT with no network** (`unshare -rn`, which works unprivileged on mfews-rianc). Tested: inside it, both `MDSplus.Connection('alcdata')` and `MDSplus.Tree(..., 'ReadOnly')` fail, so EFIT has **no route to any MDS+ server**, whatever the namelist says. For that, the run copy of each k-file gets `MDSGREEN=0`, so the Green's tables are read from `TABLE_DIR` (`/usr/local/cmod/codes/efit/green/{ec,ep,fc,re,rv}6565.cmdd`) instead of MDS+.
   - To check: that the file tables give the same results as the MDS+ ones. Plan: run the base `k*` files (magnetics only) in mode 2 and compare with EFIT21.

**Backup of the trees a mistake could overwrite.** Script: [backup_efit_trees.py](backup_efit_trees.py). Both trees were opened explicitly `'ReadOnly'`.

| tree / shot | nodes | records with data | file |
|---|---|---|---|
| EFIT21 1120906030 | 1781 | 1507 | `backup/efit21_1120906030.pkl` (44 MB) |
| EFIT01 1120906030 | 1803 | 1524 | `backup/efit01_1120906030.pkl` (61 MB) |
| EFIT21 1140701023 | 1781 | 1507 | `backup/efit21_1140701023.pkl` (48 MB) |
| EFIT01 1140701023 | 1803 | 1524 | `backup/efit01_1140701023.pkl` (61 MB) |

- EFIT01 holds a 2400-slice Fast EFIT for both shots.
- Every node's full record is stored in MDS+'s own serialized form. **All 6062 records are byte-identical to the live trees** (re-read and compared).
- Restore one record with `tree.tdiExecute('SerializeIn($)', MDSplus.Uint8Array(np.frombuffer(blob, np.uint8)))` while the tree is open. Spot checks (`cpasma`, `psirz`, `qpsi`) give data identical to the live tree.
- `*_inventory.txt` lists every node. The files are set read-only.

## 11. Phase 4: mode-2 EFIT runs (offline, no MDS+ access)

Runner: [phase4_run_efit.py](phase4_run_efit.py). Summary: [phase4_summary.py](phase4_summary.py), with output in [phase4/summary.txt](phase4/summary.txt).

For each shot/time there are two runs:
- `runs/<shot>/mode2_mag/`: the base k-file (EFIT21 settings, magnetics only);
- `runs/<shot>/mode2_kin/`: the kinetic `qx` k-file.

**Safety, as agreed**
- Each run copy gets `MDSGREEN=0` and `TABLE_DIR=kEFIT/green_local/`.
- `kefit_check_kfile.check(..., require_offline=True)` must pass.
- EFIT runs inside `unshare -rn` (no network); the runner aborts if a TCP probe to alcdata gets through.
- Outputs are local only: `g<shot>.<ms>`, `a<shot>.<ms>`, logs.

**Offline Green's tables**
- With `MDSGREEN=0`, EFIT reads its probe/coil geometry from `green/dprobe.dat`. That file ends its namelist with a bare `$`, which gfortran 7 rejects. So reading from files had evidently not been used with this build.
- `green_local/` contains links to the original `*6565.cmdd`, `rfcoil.cmdd` and `mhdin.dat`, plus a `dprobe.dat` copy whose only change is `$` → `$END`.
- `dprobe.dat` compared with EFIT21's `\efit_dprobe` (both shots):
  - probes, flux loops, turns, vessel and E-coils (183 rows): **identical**;
  - F-coils 4–15: identical;
  - **OH-stack coils 1–3 differ**: file OH1 R/W/H = 0.342/0.052/1.069 m against tree 0.348/0.069/1.087 m; OH2 Z = ±0.382 against ±0.375 m. The tree has newer OH geometry than the 2007 files, so the binary Green's tables probably differ slightly from what EFIT21 used.

**Validation: offline magnetics-only against EFIT21**

At 1120906030 1.0 s, 1140701023 1.0 s and 1140701023 1.8 s, the offline run reproduces EFIT21 closely:
- |ΔR_out|, |Δa| < 0.07 cm and |ΔZ_out| ≤ 0.35 cm;
- |Δκ| ≤ 0.004, |Δδ| ≤ 0.005;
- |Δβp| ≤ 0.007, |Δli| ≤ 0.007, |Δq95| ≤ 0.05, |Δq0| ≤ 0.01;
- χ² higher by 0.15–1.1.

The older OH tables therefore matter little, and the offline setup is good.

At **1120906030, 1.7 s** the offline run differs from EFIT21 (Z_out +1.2 cm, κ −0.06, δ_lower −0.10) and is flagged (`errfil.out`: "Error #21, Bp not consistent, error = 0.119").
- **EFIT21's own 1.700 s slice is flagged as bad:** `JFLAG=0`, `LFLAG` checks #19 and #21.
- Between 1.68 and 1.72 s EFIT21 alternates between two solutions: κ ≈ 1.45–1.47 / δ_lower ≈ 0.44–0.45 (1.68, 1.69, 1.71 s; 1.71 s is `JFLAG=1`, 1.68/1.69 are flagged #21 only), and κ ≈ 1.51 / δ_lower ≈ 0.53 (1.70, 1.72 s; flagged #19+#21).
- The offline magnetics run sits on the first (κ = 1.448, δ_lower = 0.424). The magnetics-only equilibrium is poorly determined here.

**Kinetic against magnetics-only (same offline setup; the clean comparison)**

| | 1120906030 1.0 s | 1120906030 1.7 s | 1140701023 1.0 s | 1140701023 1.8 s |
|---|---|---|---|---|
| χ² mag → kin | 9.7 → 12.5 | 10.7 → 11.2 | 11.0 → 13.9 | 8.2 → 8.3 |
| βp | 0.437 → **0.314** | 0.256 → **0.381** | 0.361 → **0.249** | 0.394 → **0.459** |
| li | 1.374 → 1.535 | 1.750 → 1.806 | 1.335 → 1.462 | 1.712 → 1.678 |
| q0 | 0.888 → **0.741** | 0.881 → **1.000** | 0.858 → **0.764** | 0.918 → **0.997** |
| q95 | 3.755 → 3.710 | 4.463 → 4.582 | 3.855 → 3.841 | 5.174 → 5.279 |
| R_out / a [cm] | −0.35 / −0.03 | +0.26 / +0.21 | −0.28 / −0.14 | +0.20 / +0.20 |
| κ, δ_l | 1.544→1.531, 0.520→0.513 | 1.448→1.480, 0.424→0.518 | 1.652→1.656, 0.529→0.525 | 1.186→1.187, 0.290→0.300 |

What the table shows:
- **Flat-top (1.0 s):** with Thomson pressure, βp drops by about 0.11–0.12 and li rises by about 0.13–0.16, with βp + li/2 roughly kept (1.12 → 1.08; 1.03 → 0.98), as expected because the magnetics mainly fix βp + li/2. q0 falls to about 0.74–0.76, and the boundary barely moves (≤ 0.4 cm).
- **Rampdown (1.7/1.8 s):** the opposite way. βp rises by 0.06–0.12, q0 → 1.0, q95 rises by about 0.1, and the boundary moves outwards by about 0.2 cm in R_out and a (V +2%).
- At 1120906030, 1.7 s the kinetic fit picks the *other* EFIT21 branch (κ = 1.48, δ_l = 0.52). The pressure constraint changes which of the two near-degenerate solutions is chosen.
- Caveats for Phase 5:
  - q0 is pulled towards 0.95 in both runs (`FWTQA=1, QVFIT=0.95, ERRORQ=0.3`);
  - the kinetic pressure has no fast-ion term (check RF heating at 1.0 s);
  - the kinetic χ² is higher. Check whether `TSAISQ` includes the pressure points, and the per-diagnostic χ².

## 12. Phase 5: flux surfaces, q and pressure, compared

Script: [phase5_compare.py](phase5_compare.py). Figures: `phase5/compare_<shot>_<ms>.pdf`, each with (a) LCFS and ψ_N = 0.2–0.95 surfaces with the TS points, (b) q(ψ_N), (c) p(ψ_N) against the TS points, (d) p′ and FF′. Tables: `phase5/pressure_fit_*.csv`, `phase5/q_summary.txt`.

Three equilibria at each time: EFIT21 (stored), mag (offline rerun of the EFIT21 settings), kin (offline kinetic). The Phase 2 figures are now PDFs too.

Implementation note: eqtools' raw flux grid for EFIT21 has the opposite sign to its own axis/LCFS flux values. The script therefore uses eqtools' `rz2psinorm` to normalise EFIT21, and the g-file ψ for the offline runs. The orientation of freeqdsk's ψ array, `psi[R, Z]`, was checked against the magnetic axis.

**q profile**

| case | eq | q0 | ψ_N(q=1) | q(0.5) | q95 | R_mag [cm] |
|---|---|---|---|---|---|---|
| 1120906030 1.0 s | EFIT21 / mag / **kin** | 0.879 / 0.888 / **0.741** | 0.17 / 0.15 / **0.31** | 1.41 / 1.42 / **1.27** | 3.84 / 3.77 / 3.72 | 69.26 / 69.22 / **68.54** |
| 1120906030 1.7 s | EFIT21 / mag / **kin** | 0.844 / 0.881 / **1.000** | 0.20 / 0.15 / **none** | 1.45 / 1.48 / 1.44 | 4.67 / 4.47 / 4.60 | 67.00 / 67.03 / 67.27 |
| 1140701023 1.0 s | EFIT21 / mag / **kin** | 0.863 / 0.858 / **0.764** | 0.19 / 0.19 / **0.31** | 1.40 / 1.40 / **1.26** | 3.92 / 3.87 / 3.85 | 68.75 / 68.72 / **68.12** |
| 1140701023 1.8 s | EFIT21 / mag / **kin** | 0.913 / 0.918 / **0.997** | 0.10 / 0.09 / **≈0** | 1.69 / 1.71 / 1.72 | 5.24 / 5.18 / 5.28 | 67.54 / 67.54 / 67.74 |

(q95 here is q at ψ_N = 0.95 from the q profile, so it differs slightly from the a-file QPSIB.)

**Flat-top (1.0 s), both shots**
- The magnetics-only fits (2-term polynomial P′) put the on-axis pressure at ≈ 330–340 kPa. The TS-derived total pressure on axis is ≈ 190–240 kPa, so the polynomial overestimates the core pressure and underestimates it at mid-radius.
- Pressure χ²/point against TS: EFIT21 ≈ 8.2–8.4, mag ≈ 7.9–8.0, kin ≈ 0.9–1.3.
- The kinetic fit has lower βp (≈ −0.12) and a smaller Shafranov shift: the magnetic axis is **0.6–0.7 cm further in**, and the inner surfaces move by about the same.
- FF′ becomes more peaked on axis (li +0.13–0.16), so **q0 falls from ≈ 0.87 to ≈ 0.75, and q = 1 moves out from ψ_N ≈ 0.17 to ≈ 0.31**. q(0.5) drops by ≈ 0.14. q95 and the LCFS barely change (≤ 0.4 cm), as expected because the boundary is fixed by the magnetics.
- p′ has a pedestal-like dip at ψ_N ≈ 0.9–0.97, where the edge knots are.
- **Caveat: ICRF heating is on** (P_RF = 3.7 and 3.0 MW). The kinetic pressure has no fast-ion term, while the magnetics measure the total. Part of the βp difference may be real fast-ion pressure that the kinetic fit leaves out, which would also lower q0. The `/TAIL` / TRANSP options are what `run_efitkts` offers for this; `/TAIL` currently has a broken include.

**Rampdown (1.7 / 1.8 s), both shots**
- In the core, the TS pressure is flatter and higher than the magnetics-only polynomial: βp +0.06–0.12, pressure χ²/point 4.2 → 0.7 and 1.6 → 0.3. **q0 → 1.00 (no q = 1 surface)**, the magnetic axis moves out by 0.2 cm, and the LCFS moves out by ≈ 0.2 cm.
- **Spline artefacts.** p′ > 0 on axis (a slightly hollow core, with the peak near ψ_N ≈ 0.05–0.1), and p′ > 0 near the edge (pressure *rising* towards ψ_N = 1). The edge feature is driven by the single bad edge point at ψ_N ≈ 0.97–1.0 (Te ≈ 0.7 keV ± 0.8–1.0 keV). The default knot set (`[0, .3, .91, .92, …, .99, 1]`, nine knots in the pedestal) has almost no data to constrain it at these times. The rampdown fits need either fewer or relocated edge knots, or removal of that point (Phase 6).
- At 1120906030, 1.7 s the kinetic LCFS follows EFIT21's X-point shape (lower X-point at Z ≈ −0.35 m). The offline magnetics-only run has the rounder bottom of the other branch (see section 11).

**Self-consistency of the mapping**
- The TS points were fitted at the ψ_N stored in the k-file, which comes from EFIT21's geometry. Mapped through the kinetic equilibrium's own ψ(R, Z), they shift by up to 0.05 in ψ_N (median +0.02 at flat-top, −0.01 to −0.02 in the rampdown).
- The kinetic pressure χ²/point then gets worse: 1.25 → 1.75, 0.72 → 2.39, 0.94 → 1.28 and 0.34 → 0.72.
- A properly converged kinetic EFIT should iterate: remap the TS points with the kinetic equilibrium, rebuild the k-file and refit until ψ_N stops changing. Alternatively, use `/realr` (real-space RPRESS), so EFIT does the mapping inside its own iterations.

## 13. Phase 6: edge filtering, L-mode basis, /realr, q0 prior

**How the pressure points enter EFIT (answer to the review question).** `get_ts_pressure` maps every TS (R, Z) point to ψ_N using EFIT21 (`efit_rz2rmid`, `TREE=efit21`). By default `run_efitkts` writes `RPRESS = −ψ_N` ([idl/run_efitkts.pro:725](idl/run_efitkts.pro#L725)). EFIT reads RPRESS < 0 as a fixed flux coordinate, so the equilibrium is solved fresh but the pressure points stay on EFIT21's ψ_N. `/realr` writes `RPRESS = R` (ZPRESS = Z), which EFIT maps itself.

**Generating the k-files.** Approved k-file-only path, `idl/run_kefit.pro`. Four variants per shot, in `runs/phase6/<shot>/<variant>/`:
- `knots5`: `ppknti=[0,.3,.6,.85,1]`, so KPPCUR = 10, against 24 for the default;
- `poly2`: `/ppoly, kppcur=2`, the same p′ form as EFIT21;
- `realr_knots5`: `/realr, ppknti=[...]`;
- `realr_default`: `/realr`.

All 16 files PASS `kefit_check_kfile.py`. A batch IDL session holding several `run_kefit` calls was killed once (exit 137, cause not found), and the same calls ran cleanly one per session.

**EFIT runs.** `phase6_run_efit.py` makes 48 offline runs (12 cases × 4 times) in `runs/phase6/<shot>/efit/<case>/`. They use the same safety layers as Phase 4 (checker, MDSGREEN=0 with local tables, `unshare -rn`), plus `IOUT=1`, which makes EFIT write `fitout.dat` including the per-point pressure χ². Extra IN1 entries are appended (last value wins) and checked to be the effective values:
- **filter**: FWTPRE = 0 for points with σTe/Te > 1, using Te from the EDAT namelist written next to IN1 (matched by Z). This drops point 11 at 1120906030 1.7 s (the Te ≈ 0.75 ± 1.0 keV point) and points 8 and 9 at 1140701023 1.8 s (ψ_N 0.97 and 1.0006). Nothing is dropped at 1.0 s.
- **q0free**: FWTQA = 0.
- **bdry**: one extra pressure point at ψ_N = 1 (RPRESS = −1), with p = 0 ± 2 kPa. This was added after the first pass, see below. EFIT's own boundary switch, KPRESSB, is documented as "should set to 0, not used".

Analysis: `phase6_compare.py` produces `phase6/summary.txt`, `phase6/points_<shot>_<ms>.csv` and `phase6/compare_<shot>_<ms>.pdf`. After all the runs, all 6062 EFIT21/EFIT01 records were re-verified byte-identical to the backup.

**1. Does EFIT really map /realr points self-consistently? Yes, verified.** We recomputed each point's χ² from the output g-file, placing the points either at EFIT21's ψ_N or at their ψ_N in the run's own equilibrium, and compared with EFIT's per-point χ² in `fitout.dat`:
- ψ-mapped runs match the EFIT21 placement (rms difference 0.005–0.4) and not their own geometry (0.5–19);
- `/realr` runs match their own geometry (0.02–0.2) and not EFIT21's (0.3–16);
- the added ψ_N = 1 point matches exactly in `/realr` runs too, so EFIT handles RPRESS signs point by point.

The point shifts between EFIT21 and the kinetic geometry are up to 0.05 in ψ_N. Without `/realr`, the "converged" kinetic fit is inconsistent by that much. For example, `knots5_filt_bdry` at 1.7 s has a χ²/pt of 0.37 as fitted and 9.3 once the points are put where its own surfaces say.

**2. L-mode basis.**
- The 2-term polynomial is too stiff: pressure χ² is 1.5–4 times higher, and in the rampdown it is clearly the wrong shape. Rejected.
- Five knots fit as well as or better than the 12-knot default, with 10 coefficients instead of 24.
- After filtering, the default 12 knots fail to converge at 1120906030 1.7 s (Error #19, error > 0.01), both ψ-mapped and `/realr`.

**3. The boundary pressure floats.** With a spline p′ (PCURBD = 0), p(ψ_N = 1) is free. Once the bad edge points are removed in the rampdown, nothing constrains ψ_N > 0.75, and p(1) goes to **16–27 kPa**, against 80–90 kPa on axis (it was 0.4–8 kPa in Phase 5). This inflates βp (up to 0.56) and li (up to 2.1). The edge TS chords outside the LCFS see SOL Te of a few eV, so a p(1) = 0 ± 2 kPa point is justified. With it:
- at 1.8 s the pressure profile falls steadily to zero;
- at 1.7 s a 7 kPa bump is left at ψ_N 0.75–0.95, where there are no data, which is within the noise;
- flat-top results barely change: p(1) was already ≈ 1.5 kPa, and the boundary-point χ² is 0.4–2.

**4. The q0 prior is doing a lot of the work.** EFIT21's EFITIN has FWTQA = 1, QVFIT = 0.95, ERRORQ = 0.3.
- Magnetics only, FWTQA = 0: q0 drops to 0.64 and 0.67 at 1.0 s. In the rampdown the fit becomes unphysical (βp = −0.10 and −0.34, li up to 3.3; Errors #2, #3, #14, #20), while χ²_mag improves only by 0.3–0.5.
- Kinetic, FWTQA = 0 (`/realr`, 5 knots, filtered): q0 = 0.38 and 0.58 at 1.0 s (0.38 and 0.60 with the boundary point), with χ²_mag only 0.3–1.6 better.
- So neither the magnetics nor magnetics plus TS pressure determine q0 or the q = 1 radius at these times. **The core q values reported here (and in EFIT21) are largely set by the prior.** A real internal constraint is needed: `run_efitkts` has a `/sawtooth` option (q = 1 at the ECE sawtooth inversion radius), or MSE if it exists for these shots.

**Recommended case, `realr_knots5_filt_bdry`, against the magnetics-only rerun:**

| | βp | li | q0 | ψ_N(q=1) | q95 | R_mag [cm] | p χ²/pt (own geometry) |
|---|---|---|---|---|---|---|---|
| 1120906030 1.0 s, mag | 0.437 | 1.37 | 0.89 | 0.15 | 3.77 | 69.22 | — |
| 1120906030 1.0 s, kin | 0.372 | 1.47 | 0.81 | 0.26 | 3.76 | 68.70 | 0.75 |
| 1120906030 1.7 s, mag | 0.256 | 1.75 | 0.88 | 0.15 | 4.47 | 67.03 | — |
| 1120906030 1.7 s, kin | 0.375 | 1.62 | 0.93 | 0.02 | 4.80 | 67.17 | 0.46 |
| 1140701023 1.0 s, mag | 0.361 | 1.34 | 0.86 | 0.19 | 3.87 | 68.72 | — |
| 1140701023 1.0 s, kin | 0.268 | 1.47 | 0.81 | 0.33 | 3.87 | 68.20 | 1.25 |
| 1140701023 1.8 s, mag | 0.394 | 1.71 | 0.92 | 0.09 | 5.18 | 67.54 | — |
| 1140701023 1.8 s, kin | 0.374 | 1.77 | 0.95 | 0.02 | 4.73 | 67.58 | 0.18 |

- Flat-top: the axis moves in by 0.5 cm, and the Phase 5 picture (lower βp, q = 1 further out) survives. It is weaker with `/realr` (ψ_N(q=1) 0.26–0.33, against 0.31 in Phase 5). The RF fast-ion caveat still applies.
- Rampdown: q0 just below 1, with a q = 1 surface at most tiny.
- **q95 and the edge current are poorly determined in the rampdown.** Across the kinetic variants q95 ranges 4.3–4.8 (1.7 s) and 4.4–5.3 (1.8 s), while χ²_mag changes by ≤ 2. The LCFS itself moves by ≤ 0.2 cm in every variant.

**Final figures.** `phase6_final_plots.py` → `phase6/final_<shot>_<ms>.pdf`. Same layout as Phase 5, with EFIT21, the magnetics-only rerun and the recommended kinetic case (`realr_knots5_filt_bdry`). The TS points are drawn at their ψ_N in the kinetic equilibrium, which is where EFIT fitted them.

## 14. Phase 7a: sawtooth survey and inversion radius

**Data** (read-only, `phase7_fetch_sawtooth_data.py` → `data/sawtooth_<shot>.npz`):
- GPC ECE: 9 channels, 20 kHz, keV;
- GPC2: 19 channels, 4 kHz;
- XTOMO arrays 1 and 3, via `xtomo.xtomo_mds.read_xray_brightness`, averaged down to 50 kHz;
- Ip and B_t.

**FRCECE is not usable for these shots.** Its channels are uncalibrated or noise-dominated (channel 32 swings by 10⁴–10⁵ around a large negative offset).

**ECE channel radii.** The stored GPC/GPC2 radii are given on EFIT times ending at 1.68 s (1120906030) and 1.92 s (1140701023). Later radii are extended with R ∝ B_t. B_t is ramped down in the rampdown (5.2 → 4.5 T by 1.7 s), so the channels move inward by up to about 12%. Crash detection therefore uses whichever GPC channel is nearest the EFIT21 axis at each time, re-chosen every 10 ms.

**Analysis** (`phase7_sawteeth.py` → `phase7/overview_*.pdf`, `zoom_*.pdf`, `inversion_*.pdf`, `crashes_*.csv`, `summary.txt`):
- A crash is a drop of more than 6σ and more than 1.5% in the 0.2 ms means on either side of a point.
- R_inv is the first negative-to-positive zero crossing, going outward on the low-field side, of ΔTe/Te from GPC + GPC2. It is averaged over the crashes within ±20 ms, or the nearest 3 within ±50 ms.

**Both shots sawtooth through the whole rampdown.**
- **1120906030:**
  - 0.7–1.4 s: large sawteeth, period 13–20 ms, core ΔTe/Te 40–60%;
  - from about 1.45 s: small, fast ones, about 6 ms at 1.5 s, falling to about 3 ms at 1.75 s, core ΔTe/Te ≈ 15%;
  - the last crash is at 1.779 s, at the disruption.
- **1140701023:**
  - up to about 30 ms at 1.0–1.2 s (ICRF on), 13 ms at 1.3 s, 10 ms at 1.5 s, then 3.5–4.8 ms from 1.6 s;
  - the last crash is at 1.849 s (Ip ≈ 300 kA);
  - after that there are no ECE crashes, but there is a strong, steady oscillation of about 1 kHz on the outer SXR chords (not identified).

**Inversion radius against q = 1.** Outboard R at Z = 0, in cm. The ψ_N of R_inv is given in the mag / kin equilibria.

| | R_inv (ECE) | ψ_N(R_inv) mag / kin | EFIT21 R(q=1) | mag R(q=1) | kin R(q=1) |
|---|---|---|---|---|---|
| 1120906030 1.0 s | 79.7 | 0.32 / 0.36 | 76.7 | 76.3 | 77.9 |
| 1120906030 1.7 s | 75.9 | 0.27 / 0.23 | 74.3 | 73.5 | 69.4 |
| 1140701023 1.0 s | 78.7 | 0.30 / 0.34 | 76.5 | 76.4 | 78.5 |
| 1140701023 1.8 s | 73.7 | 0.16 / 0.15 | 72.4 | 72.0 | 69.9 |

- EFIT21's R(q=1) tracks R_inv in time throughout both shots, but sits 1.3–3 cm inside it.
- At flat-top, the kinetic fit's q = 1 (Phase 6) agrees with R_inv to within 0.2–1.8 cm.
- In the rampdown the kinetic fit is the worst of the three: q0 ≈ 0.93–0.95 puts q = 1 almost on the axis, while the data put q = 1 at ψ_N ≈ 0.15–0.27. This fits the Phase 6 finding that q0 is set mostly by the prior.

**Caveats on R_inv:**
- The ECE positions use the cold resonance. The relativistic downshift moves the emission inward by about R·Te/511 keV, i.e. 0.4–0.8 cm here.
- The channel spacing is about 2–2.7 cm.
- R_inv is close to, but not identical to, the q = 1 radius (r_s ≲ r_inv < r_mix in the Kadomtsev picture).
- Overall uncertainty is about ±1 cm.
- The large flat-top crashes have a wide mixing region (ΔTe > 0 out to R ≈ 88 cm).
- A cross-check of R_inv with the SXR chords or xTomo inversions has not been done yet.

**Soft X-ray cross-check** (`phase7_sxr_check.py` → `phase7/sxr_check_<shot>_<ms>.pdf`, `sxr_trace_<shot>.pdf`, `sxr_summary.txt`):
- **Chords:** XTOMO arrays 1 (top view) and 3 (outboard midplane view), 76 chords. The flagged-bad chords (array 1: 1, 19; array 3: 12, 14) and dead ones are dropped, leaving 69–70 used. Geometry comes from `xtomo.xtomo_mds.read_xtomo_geometry`, cached in `data/xtomo_geom_<shot>.npz`.
- **Crash change:** for each ECE-detected crash, db = ⟨b⟩(0.15–0.6 ms after) − ⟨b⟩(0.6–0.15 ms before).
- **Two estimates in each geometry** (EFIT21, offline mag, Phase 6 kin):
  - (A) chord space: db/b against chord-tangency ψ_N, which is biased inward by line integration;
  - (B) local: db inverted on 25 ρ shells with the xTomo path-length matrix, using signed 2nd-difference-regularised least squares (xTomo's own solver is NNLS, which can't represent a signed change).

**Result**

| | ICRF off (small sawteeth, incl. the whole rampdown) | ICRF on (large, long-period crashes) |
|---|---|---|
| Local SXR − ECE R_inv, 1120906030 (median, 16–84%) | −0.2 cm [−1.0, +0.6] | −4.9 cm [−6.9, −0.5] |
| Local SXR − ECE R_inv, 1140701023 (median, 16–84%) | +0.1 cm [−0.2, +0.8] | −2.0 cm [−3.4, −0.2] |

- At the test times:
  - 1140701023 1.8 s: SXR ψ_N(R_inv) is 0.147–0.164 in all three geometries, identical to ECE (R 73.7 vs 73.8 cm);
  - 1120906030 1.7 s: SXR R 76.3–76.8 cm against ECE 75.9 cm;
  - chord-space estimates are 1–3 cm inside, as expected.
- During the ICRF-heated large crashes, every SXR chord brightens at the crash (Δb/b > 0 even on the central chord, while the core Te drops by 40–60%). So the SXR change is not a Te proxy there, and it doesn't give an inversion radius. Possible causes include impurity or density redistribution, or the filter response at 4–6 keV; this was not investigated.
- **Conclusion:** the rampdown inversion radii are confirmed by two independent diagnostics to about ±1 cm. The flat-top (ICRF) values rest on ECE alone.

## 15. Phase 8: q = 1 at the ECE inversion radius, and pressure regularity

**Scripts:** `phase8_run_efit.py` (runs in `runs/phase8/<shot>/<case>/it<k>/`) and `phase8_compare.py` (`phase8/summary.txt`, `compare_*.pdf`, `smoothing_*.pdf`, `sensitivity_*.pdf`). All runs are offline with the Phase 4 safety layers. The base k-files are the Phase 6 `/realr` + 5-knot files, with edge filter, boundary point and IOUT = 1.

**EFIT inputs**, appended (last value wins) and checked to be the effective values:
- **q = 1:** IN1 `FWTQA=0` (prior off), plus INWANT `NQWANT=1, FWTXXQ=1, FQSIW=1, JWANTM=1, SIWANTQ=ψ_N`. This is the same set `run_efitkts /sawtooth` writes. SIWANTQ is a fixed ψ_N, so it is iterated: map R_inv (ECE, Z = 0, outboard) into each run's own output equilibrium, and repeat until the change is < 0.002 (max 8 runs).
  - Converges in 1–4 runs. The exception is `q1` at 1140701023 1.0 s, which flips between ψ_N 0.350 and 0.355; q at R_inv is 1.00 ± 0.01 either way.
  - FWTXXQ = 1 is a soft weight: in the final runs q(R_inv) = 0.95–1.04.
- **p′(0) = p′(1) = 0:** `KPPBDRY=1,0,…,0,1`, `PPBDRY=0,…` (p′ fixed at the first and last spline knots). Exact in every run.
- **p(1) = 0:** boundary point p(ψ_N = 1) = 0 ± 0.5 kPa. The result is p(1) = 0.01–0.07 kPa in the rampdown and 1.1–1.6 kPa at flat-top (< 1% of p0).
- **Optional FF′(1) = 0:** `FCURBD=1`.
- **Knots and tension:** set directly with `KPPKNT/PPKNT/KPPCUR=2·KPPKNT` and `PPTENS`.

**Results** (`phase8/summary.txt`):
- **q = 1 changes q0 substantially** compared with the q0 prior:
  - flat-top: q0 ≈ 0.73–0.78, ψ_N(q=1) ≈ 0.34–0.38;
  - rampdown: q0 ≈ 0.80–0.86, ψ_N(q=1) ≈ 0.14–0.23.
  - Magnetics-only + q = 1 gives similar q0 (0.69–0.82). So q0 now follows the sawtooth data, not the prior.
  - Sensitivity to R_inv ± 1 cm: q0 moves by about ±0.1 and ψ_N(q=1) by about ±0.05.
- **Edge current.** Without the p′ conditions, the Phase 6 and q1 kinetic fits have large current at the LCFS: J_φ ≈ +2 to +3 MA/m² at flat-top and −3.2 to −3.8 MA/m² at 1140701023 1.8 s. With p′(1) = 0 the edge J_φ is ≤ 0.7 MA/m² (ff1: ≤ 0.4), against a core of 12–18 MA/m².
- **Knots: p′ = 0 at both ends needs better knots than `[0, .3, .6, .85, 1]`.**
  - With those knots the spline overshoots: a 17 kPa pressure bump at ψ_N ≈ 0.85 at 1120906030 1.7 s, and a 21 kPa dip-and-bump at 1140701023 1.0 s.
  - Evenly spaced `[0, .25, .5, .75, 1]` fixes the rampdown: monotonic p, χ²_P/pt 0.16, and χ²_mag 16 → 14.
  - Flat-top 1140701023 has pedestal-like TS pressure (about 15–25 kPa at ψ_N 0.85–0.98) and no data between 0.62 and 0.82. It needs a knot at 0.9.
  - **`[0, .25, .5, .75, .9, 1]` with tension 20 (`q1_ppbc_k6_t20`) gives monotonic pressure at all four times** (largest non-monotonic rise ≤ 0.6 kPa; no region with p′ > 0).
  - Its pressure χ²/pt is 1.49, 0.33, 3.10 and 0.06. The 3.10 at 1140701023 1.0 s comes from a flatter core (p0 = 161 kPa; across the variants the core is 155–233 kPa, i.e. poorly constrained by the few central TS points).
- **The magnetics χ² rises** at 1120906030 1.7 s (10.7 → 13.8 for k6_t20). There the kinetic βp is 0.35, against 0.17 for magnetics + q = 1.
  - At 1140701023 1.8 s: 0.45 against 0.33.
  - Kinetic βp in the rampdown is consistently above the magnetics + q = 1 value. One candidate: `run_efitkts` by default sets p = 2 p_e (Ti = Te via `cp=2`, n_i = n_e since no `zeff` is given), which overestimates p for Zeff > 1 or Ti < Te. Not tested.
- **Error flags:** Error #20 (βp + li/2 consistency) and #21 (Bp consistency) appear in some variants. #21 also appears in the magnetics-only rerun at 1120906030.

**Current recommendation for M3D-C1 input:** `q1_ppbc_k6_t20`, i.e. `/realr`, edge filter, q = 1 at R_inv (iterated), FWTQA = 0, p′(0) = p′(1) = 0, p(1) = 0 ± 0.5 kPa, knots `[0, .25, .5, .75, .9, 1]`, tension 20. Optionally add FCURBD = 1 for J_φ(1) ≈ 0 (not yet combined with these knots).

### 15.1 Rampdown: monotone, non-negative edge pressure (kEFIT extension, `edge=` case option)

**The problem.** EFIT cannot impose p ≥ 0 or a monotonic pressure. The Phase 6 `/realr` fit at 1140701023 1.8 s reaches −13 kPa at ψ_N ≈ 0.89. The Phase 8 `q1_ppbc_k6_t20` fits are non-negative, but at 1120906030 1.7 s they still rise by 0.6 kPa near ψ_N 0.8 (p′ > 0 over 15% of ψ_N > 0.5).

**First attempt, rejected: fixing p′ at the knots beyond ψ_m to a model** (KPPBDRY/PPBDRY).
- The PPBDRY sign is opposite to the g-file p′: fixing v gives g-file pprime = −v, in Pa/(Wb/rad).
- Fixing p′ to *nonzero* values at interior knots breaks the fit, even when the values are the free fit's own output. χ²_mag goes 8.7 → 138–800 (1140701023 1.8 s) and 13.8 → 22–1622 (1120906030 1.7 s), with Errors #1, #4 (Ip mismatch > 8%) and #19.
- Fixing p′ to zero (the p′(0) = p′(1) = 0 conditions) is fine.
- My guess is an interaction with EFIT's per-iteration current normalisation of the basis coefficients. I did not check this in the source.

**Adopted: the edge model as data.** Option `edge=dict(psi_m=…)` in `phase8_run_efit.py`, rampdown times only:
- **Model:** p = p_m ((1 − ψ_N)/(1 − ψ_m))^α, with α ∈ [1.5, 10]. This gives p(1) = 0, p′(1) = 0 and p′ ≤ 0.
  - p_m is the previous iteration's EFIT p(ψ_m), so p is continuous at ψ_m.
  - α is fitted to the TS points beyond ψ_m, in the previous geometry. With no points there, α is set by p′ continuity.
- **Synthetic points** every 0.05 in ψ_N from ψ_m + 0.05 to 0.95: RPRESS = −ψ_N, error max(5%, 0.5 kPa). The TS points beyond ψ_m get FWTPRE = 0.
- **Refitting:** the model is refitted every iteration together with the q = 1 location. Stop when Δψ < 0.002 and p_m, α change by < 3%.
- **Base:** `q1_ppbc_k6_t20`, i.e. q = 1, p′(0) = p′(1) = 0, p(1) = 0, knots `[0, .25, .5, .75, .9, 1]`, tension 20.

**Results** (`phase8/edge_<shot>_<ms>.pdf`, `phase8/summary.txt`):

| | iterations | q(R_inv) | q0 | ψ_N(q=1) | βp | χ²_mag | χ²_P/pt | min p | largest rise |
|---|---|---|---|---|---|---|---|---|---|
| 1120906030 1.7 s, `q1_k6_t20_edge50` | 4 | 1.006 | 0.81 | 0.23 | 0.32 | 13.3 | 0.40 | −0.05 kPa | 0.1 kPa |
| 1120906030 1.7 s, `q1_k6_t20_edge60` | 4 | 0.999 | 0.77 | 0.24 | 0.34 | 13.8 | 0.17 | −0.002 kPa | 0.04 kPa |
| 1140701023 1.8 s, `q1_k6_t20_edge50` | 2 | 0.992 | 0.85 | 0.15 | 0.44 | 8.6 | 0.10 | +0.01 kPa | 0 |
| 1140701023 1.8 s, `q1_k6_t20_edge60` | 2 | 0.945 | 0.80 | 0.20 | 0.44 | 8.7 | 0.10 | +0.01 kPa | 0 |

- The −0.05 kPa at ψ_N ≈ 0.94 is spline ripple about a model pressure that is essentially zero there (α ≈ 4); it is 0.05% of p0.
- **Tension 5 instead of 20** (`q1_k6_t5_edge50`): the edge stays monotonic, but the core develops a hollow 5 kPa bump (p′ > 0 near the axis) at 1120906030 1.7 s. Tension 20 is kept. Its cost is a kink in p′ at the ψ_N = 0.5 knot (p′ is nearly piecewise-linear), which shows up as a small corner in J_φ.
- At 1140701023 1.8 s only 2 filtered TS points lie beyond ψ_N 0.5 (1 beyond 0.6), so the edge shape there is mostly the model.

**Recommendation for M3D-C1:**
- **Rampdown:** `q1_k6_t20_edge50`.
- **Flat-top:** `q1_ppbc_k6_t20`, with no edge model.
- If strict p ≥ 0 is needed downstream, floor p at 0 (the largest violation is 0.05 kPa).

## 16. Clean pipeline, and the ±0.05 s check

**The pipeline.** The workflow of sections 13–15.1 is now `run_kefit_pipeline.py` plus the `kefit/` package. Usage, defaults and outputs are documented in `README_kEFIT.md`. It reproduces the Phase 8 results: at 1140701023 1.8 s, q0 0.84 vs 0.85 and βp 0.438 vs 0.438. It starts the iteration from the magnetics-only geometry instead of the Phase 6 fit.

**Changes made during this check:**
- **Under-relaxation:** after the first update, SIWANTQ is the mean of the old and re-mapped values.
- **Tolerance:** TOL_PSI is 0.005 instead of 0.002. EFIT's run-to-run jitter in ψ_N(R_inv) is about 0.003–0.006, so 2-cycles appeared at 1120906030 0.95 s and 1140701023 1.84 s.
- **Automatic warnings:** non-converged fits, non-monotonic or negative p, |q(R_inv) − 1| > 0.05, and TS/TCI outside 0.8–1.2.

**Times.**
- **1120906030:** 0.95/1.05 s and 1.65/1.75 s. Its even TS frames agree with TCI (1.04–1.15).
- **1140701023:** 0.96/1.04 s and 1.76/1.84 s, the nearest odd TS frames. Its even frames at ±0.05 s have TS/TCI = 0.53–0.61.

**Results** (`output/<shot>/summary.txt`). The defaults hold across ±0.05 s; no smoothing parameter needs to change.
- **Rampdown** (edge model ψ_m = 0.5), at all six times:
  - monotonic p (largest rise ≤ 0.08 kPa, p ≥ −0.03 kPa);
  - pressure χ²/pt 0.26–1.6;
  - ψ_N(q=1) = 0.21–0.23 at 1120906030 and 0.08–0.17 at 1140701023.
- **Flat-top, 1120906030** (no edge model): fine at all three times. Monotonic, pressure χ²/pt 1.1–2.4, q(R_inv) ≈ 1.00.
- **Flat-top, 1140701023 0.96 s:** the default fit fails (Error #19; 57 kPa bump). A TS outlier at ψ_N ≈ 0.6 sits above points further in. At 1.04 s there is a 3.1 kPa rise.
  - With `--edge-model` all three flat-top times are clean: pressure χ²/pt 0.3–0.9, q(R_inv) = 1.00.
  - But the model under-predicts the pedestal-like flat-top edge TS (15–35 kPa at ψ_N 0.8–0.95, against about 5–10 kPa).
  - Those runs are kept in `output/1140701023/flattop_with_edge_model/`.
- **q = 1 is not met exactly at 1140701023 1.76 s:** q(R_inv) = 1.056 and q0 = 0.94. The core q is very flat there. FWTXXQ = 5 instead of 1 made no difference (1.06), so the default weight is kept.
- **1140701023 1.84 s:** TS/TCI = 0.77 (flagged). βp = 0.55 and q95 = 6.3, against 0.44 and 5.5 at 1.8 s.
- **MDS+:** EFIT21/EFIT01 re-verified byte-identical after all runs.

**Correction (same day): one IDL call per time.**
- The first pipeline version passed all times of a run to IDL in one call. With 3 times, `get_ts_pressure` applies its 3×3 median over (requested times × core channels) (section 3). So the *middle* time was median-mixed with the frames 40–50 ms either side, which on 1120906030 means mixing the even/odd laser calibrations.
- In the affected k-files this changed individual pressure points by up to 28–42%: 1120906030 1.0 s and 1.7 s, and 1140701023 1.0 s. 1140701023 1.8 s happened to be unchanged.
- `kefit/kfiles.py` now makes one IDL call per time, and all runs were repeated.
- Effects on the results:
  - 1120906030 1.0 s: p0 234 → 215 kPa and βp 0.406 → 0.358, now matching Phase 8 (216 kPa, 0.358);
  - 1140701023 1.0 s (default, no edge model): it now has a 2.1 kPa outward pressure rise (flagged);
  - the other times are unchanged to within the iteration jitter.


## 17. Multi-shot test: consecutive TS frames (Dec 2026)

Shots: 1120207008, 1140815006, 1110316031, 1110316020, 1160930033, 1160714026, 1120927010,
1120927019, plus 1120906030 and 1140701023. All have EFIT21 (1 ms), Thomson, TCI, GPC and GPC2,
and 1.5–5 MW of ICRF.
- 1160930033 (−5.7 T): GPC is on the high-field side, so R_inv comes from GPC2 only.
- 1160714026 (2.7 T): no usable ECE, so no q = 1 constraint (the EFIT21 q0 prior is kept).
- IDL k-file generation worked for the 2011 and 2016 TS data and for reversed B_t.

**Phase 1** (one time per shot): all fitted, MDS+ unchanged. Pipeline fixes for "no sawtooth
crashes at all": the crash count print and the summary line with q(R_inv) = None.

**Phase 3** (every TS frame in 0.1–0.2 s windows, about 130 fits):
- Where the TS frames agree with the TCI, the kinetic β_p is about as steady as the
  magnetics-only fit (1160714026: ratio 1.0).
- Alternating TS calibration shows up as a β_p even − odd offset of ±0.05–0.06 (2011 shots,
  1140701023).
- Within one parity, p0 correlates with the sawtooth phase (0.7–0.94).
- q0 jitters by 0.03–0.11.

**Phase 5** (options a, b, d):
- `--ts-scale-tci`: removes the parity offset (1110316020 β_p jitter 0.055 → 0.014; 1140701023
  0.081 → 0.042; even − odd β_p mostly < 0.02).
- `--ts-frames agree`: similar, but uses half the frames.
- `--edge-model auto`: deciding per frame increased the jitter (1160930033 β_p 0.021 with the
  edge model always on, 0.046 per frame). It now decides once per run, and is the default.
  The edge stage was applied to 9 of the 10 windows.
- At flat-top the edge-model α often sits at its 1.5 floor (pedestal-like edge). A few
  frames hit MAX_IT with p_m creeping; SIWANTQ itself converged.
- Final setting (auto + TCI scaling), β_p jitter kinetic / magnetics-only: 1.1 (1160930033),
  0.8 (1160714026), 1.7 (1110316020, 1120927010), 2.3–3 (most others), 3.6 (1120927019),
  8 (1120906030; 21 ms sawtooth period).
