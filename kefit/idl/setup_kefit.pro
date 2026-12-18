; setup_kefit.pro  --  TEMPLATE of an IDL batch file. kefit.kfiles writes a copy with
; {KEFIT_IDL_DIR} replaced by the installed kefit/idl folder and {WOLFE_DIR} by the folder
; holding the original run_efitkts routines (/mnt/home/wolfe or /home/wolfe, depending on
; how home folders are mounted on the machine), and runs it with '@'.
;
; Replaces the compile-time "@" include lines in run_efitkts.pro, edit_kfile.pro and
; spawn_efitk.pro, which point at paths that no longer exist on Linux
; (/home/wolfe/..., ~wolfe/..., VMS user10:[...] and cmod$models:[...]).
;
; 1. Wolfe's directories are APPENDED to !path, so they only supply routines that are
;    otherwise missing (tau_eq, find50, sauter, ...) and never shadow the maintained
;    versions in /usr/local/cmod/idl (e.g. efit_rz2rmid, efit_check).
; 2. Files whose routine names collide with something already on !path, or that hold
;    several routines, are compiled explicitly by full path:
;      edit_arr.pro  defines read_arr/write_arr; a different read_arr.pro (iScope) is on !path
;    and the kEFIT local (patched) copies are compiled last so they are the ones used.
;
; Not compiled (only needed for options we do not use):
;   /usr/local/cmod/idl/GENIE/mlr_functions, neutron_rate  -> only for /HIREX_TI
;   /mnt/home/wolfe/idl/run_efit/tail_pressure.pro (has its own broken @ include) -> only for /TAIL
!path = !path + ':' + '{WOLFE_DIR}/idl/run_efit'           $
              + ':' + '{WOLFE_DIR}/vms-idl/idl/cmod/efit'   $
              + ':' + '{WOLFE_DIR}/vms-idl/idl/version2'
.compile {WOLFE_DIR}/idl/edit_arr.pro
.compile {WOLFE_DIR}/vms-idl/idl/cmod/efit/filhd.pro
.compile {WOLFE_DIR}/vms-idl/idl/cmod/efit/struct2nml.pro
; find_nml_end: KEFIT-LOCAL rewrite (double-quote aware), replaces the run_efit version
.compile {KEFIT_IDL_DIR}/find_nml_end.pro
.compile {WOLFE_DIR}/idl/run_efit/get_ts_pressure.pro
.compile {WOLFE_DIR}/idl/run_efit/nustar.pro
.compile {KEFIT_IDL_DIR}/spawn_efitk.pro
.compile {KEFIT_IDL_DIR}/edit_kfile.pro
.compile {KEFIT_IDL_DIR}/run_efitkts.pro
.compile {KEFIT_IDL_DIR}/run_kefit.pro
