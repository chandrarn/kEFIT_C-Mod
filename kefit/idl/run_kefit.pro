pro run_kefit, shot, times, rundir=rundir, _extra=_extra
;+
; kEFIT wrapper around the LOCAL (safety-patched) run_efitkts.pro.
; Generates kinetic k-files ONLY: EFIT is run in mode -5 to make the base
; k-files (settings read from the magnetics-only EFIT21 tree), then the Thomson
; pressure profile is added. Nothing is written to MDS+:
;   - the local run_efitkts forces mdsout=0, keqdsk=1 in IN1 and has the
;     /RUNEFIT tree-writing block commented out;
;   - the local spawn_efitk refuses mode 2.
;
;
; Normally called by the Python pipeline (kefit/kfiles.py), which first runs the
; filled-in setup_kefit batch file and sets LD_LIBRARY_PATH (see below). By hand:
;   @<work folder>/setup_kefit
;   run_kefit, 1120906030, [1.0], rundir='/some/folder', /realr
; The Python pipeline (kefit/kfiles.py) calls this ONCE PER TIME: get_ts_pressure
; median-filters across the requested times when 3 or more are given in one call.
;
; Arguments:  shot  -> C-Mod shot number
;             times -> times in seconds
; Keywords:   rundir -> output directory (required)
;             _extra -> passed on to run_efitkts (e.g. /fixbdr, /realr, minsig=...)
;-
if n_elements(rundir) eq 0 then message, 'run_kefit: rundir= is required'
file_mkdir, rundir

; The public EFIT binaries (built Jan 2024) need the GCC-7 Fortran runtime
; libgfortran.so.4, which Ubuntu 26.04 no longer ships. A copy extracted from the
; Ubuntu 18.04 package libgfortran4_7.5.0-3ubuntu1~18.04 (SHA256 checked against
; the Ubuntu archive index) is shipped in kefit/lib. The Python pipeline puts that
; folder on LD_LIBRARY_PATH when it starts IDL; EFIT is spawned from IDL, so it
; inherits it. (By hand: setenv, 'LD_LIBRARY_PATH=<kefit>/lib:' + getenv('LD_LIBRARY_PATH'))

; edit_kfile reads the base k-files by relative name, so work inside rundir
cd, rundir, current=old_dir
catch, err
if err ne 0 then begin
   catch, /cancel
   cd, old_dir
   message, /reissue_last
endif

run_efitkts, shot, times,                                 $
   tree    = 'efit21',                                    $ ; magnetics-only base EFIT
   exe     = '/usr/local/cmod/codes/efit/bin/efitd6565d', $ ; 65x65 grid, double precision
   dir     = '.',                                         $
   mode5   = -5,                                          $ ; base k-file settings from tree
   sigpr   = 1,                                           $ ; SIGPRE = propagated TS errors
   _extra  = _extra

; KEFIT-LOCAL SAFETY: the base k-files written by EFIT mode -5 (k<shot>.<ms>) carry
; the source tree's MDSOUT=1 and MDS_TREE='efit21'. They are only inputs to
; edit_kfile, but neutralise them so that no k-file on disk could write to MDS+.
foreach kfile, file_search('k*.?????*') do begin
   lines = read_arr(kfile, err, max_lines=2000)
   hit = where(stregex(lines, '^[ ]*MDSOUT[ ]*=[ ]*[1-9]', /boolean, /fold_case), nhit)
   if nhit gt 0 then begin
      lines[hit] = ' MDSOUT=          0,'
      write_arr, lines, kfile, err
      message, /info, 'KEFIT-LOCAL: set MDSOUT=0 in base k-file ' + kfile
   endif
endforeach

catch, /cancel
cd, old_dir
end
