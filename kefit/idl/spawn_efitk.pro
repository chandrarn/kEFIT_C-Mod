; KEFIT-LOCAL: include removed (compiled by setup_kefit.pro): @/home/wolfe/vms-idl/idl/cmod/efit/filhd.pro
pro spawn_efitk,shotno,times,TREE=source_tree,mode=mode,key=key,exe=exe,dir=dir,$
	comfile=comfile,gslfile=gslfile,logfile=logfile,errfile=errfile,$
        chdir=chdir,exit_msg=exit_msg,$
	nospawn=nospawn,nocore=nocore,submit=submit,debug=debug
;+ 
; SPAWN_EFITK
;
; Write a command file to generate EFIT input files (mode=5) 
; or run from K-files (mode=2), and either spawn or submit it. 
; 
; Arguments
;	SHOTNO	long	CMOD Shot number
;	TIMES	FLTarr	Times in MSEC for which efits are required
;
; Keywords:
;	mode	INT	EFIT mode, ==2	Run from an input file
;			   	   ==5	Generate an input file [DEFAULT]
;                                  ==-5 Generate an input file using data and
;                                       setup parameters from the MDSplus tree,
;                                       rather than a snap file.
;       tree    STR     If mode==-5, the EFIT tree to be used as the source
;                       of the setup parameters in the KFILE. Defaults
;                       to 'ANALYSIS'. Tree must exist for specified shot number.
; 	key	STR	Initial string to apply to shot number encoding.
;			Defaults to "K"
;	exe	STR	File spec for EFIT executable to be run. 
;			defaults to efitx:efitd where efitx is 
;			the appropriate platform-dependent directory 
;	dir	STR	Default directory in which comfile if to be
;			located and EFIT is to be run. Defaults to 
;			SYS$SCRATCH.
;	comfile STR	Name of command file. Defaults to RUN_EFIT.COM
;	gslfile STR	Name of Good Shot List File. Defaults to GSL.TXT.
;			IF present and non-zero, and mode==5, then a 
;			sequence of ishot itime lines is written to gslfile.
;			and the gslfile name is specified in the comfile.
;	logfile STR	Name of a file to receive output (instead of stdout);
;			defaults to "logfile"
;	errfile STR	Name of a file to receive stderr output; defaults to errfile
;	chdir	STR	If present and non-null, a directory to change default
;			to, under directive in the COMFILE. This is normally
;			handled in the IDL parent with the DIR keyword. Note
;			that unlike the behavior under DIR, the COMFILE does
;			not return to the previous default directory before
;			exiting. 
;	exit_msg  STR	If present and non-null, a string sent to stdout at
;			the conclusion of the COMFILE, before the exit
;			statement is executed. 
;	nospawn		If present and non-zero, the comfile is set up (mode 6)
;			but not run
;	nocore		(Unix only) If present and non-zero, restrict size of
;			core files to 0b using ulimit -c 0
;	sub		If present and non-zero, the comfile is submitted to
;			a Batch QUEUE rather than run immediately.
;
;	debug		If present and non-zero, stop at hte end and check it out.
;
; Revisions:
;	2/29/96	Created - smw
;	10/24/96 Changed default to use public EFITX:EFITD executable
;	02/18/2000	Call FILHD.PRO instead of using local calculation
;	05/08/2001	Add GSLFILE keyword (works only for EFIT mfvers ge 05/08/2001).
;	06/27/2001	Modify for Unix
;	10/05/2001	Added LOGFILE and ERRFILE keywords
;	10/10/2001	Fix chmod to deal with comfile, instead of explicit "RUN_EFIT.COM"
;	03/05/2002	Change unix default efitx directory 
;	03/07/2002	Add nocore switch (unix only)
;	03/15/2002	Added CHDIR and EXIT_MSG keywords
;	11/13/2002	Change default exe to efitdd (from efitd)
;       04/16/2008      Change @ line to point to /home/wolfe/vms-idl instead
;                         of /user10/wolfe/idl. Allow mode=-5 for mds defaults.
;       05/16/2011      Add TREE keyword for use with mpde=-5 for mds defaults.
;-
os = !version.os_family
if n_elements(key) eq 0 then key='K'
if n_elements(exe) eq 0 then begin
  case os of
   'vms' : begin
	     if not trnlog("efitx",lnm) then begin
		if mds$value('axp()') then setlog,'efitx','cmod$models:[mhd.analysis.efit.axp]' $
					else setlog,'efitx','cmod$models:[mhd.analysis.efit.vax]'
	     endif
	     exe='EFITX:EFITD'
	   end
   'unix': begin
	     lnm=getenv('EFITX')
	     if (lnm eq '') then begin
		setenv,'EFITX=/usr/local/cmod/codes/efit/bin'
	     endif
             exe=filepath(root=getenv('EFITX'),'efitdd')
	   end
   else :  print,'Unsupported OS ',os
  endcase
endif
if n_elements(dir) eq 0 then if (os eq 'vms') then dir='sys$scratch' else dir='.'
if n_elements(comfile) eq 0 then comfile='RUN_EFIT.COM'
if n_elements(logfile) eq 0 then logfile='logfile'
if n_elements(errfile) eq 0 then errfile='errfile'
if keyword_set(GSLFILE) then begin
	sgf=size(gslfile)
	if sgf[sgf[0]+1] ne 7 then gslfile='GSL.TXT'
endif
if n_elements(mode) eq 0 then mode=5
if shotno le 999999 then forshot='(i6.6,".",i5.5)' else forshot='(i9.9,".",i5.5)'
cd,dir,current=old_dir
nt = n_elements(times)
if nt eq 0 then message,' Error - no times'
if mode ne 2 and abs(mode) ne 5 then message,' Error - Unsupported mode'
; KEFIT-LOCAL SAFETY: mode 2 runs EFIT on k-files, which writes to MDS+ if the
; k-file has MDSOUT=1 (inherited from the source tree's EFITIN). In kEFIT, mode 2
; is only run by our own script after every k-file has been checked for MDSOUT=0.
if mode eq 2 then message,'KEFIT-LOCAL: mode 2 disabled in spawn_efitk (possible MDS+ write).'
;
openw,lun,comfile,/get_lun
if (os eq 'unix') then begin
    printf,lun,'#! /bin/sh'
    if keyword_set(nocore) then printf,lun,'ulimit -c 0'
endif
if keyword_set(chdir) then case os of
    'vms' : printf,lun,"$ SET DEFAULT "+chdir
    else  : printf,lun,'cd '+chdir
endcase
if (os eq 'vms') then printf,lun,"$ RUN "+exe else printf,lun,exe+' <<EOF >'+logfile+' 2>'+errfile
printf,lun,mode
if abs(mode) eq 5 then begin		; Generate comfiles
	printf,lun,'0'		; command file name ( 0=none) ?
	if keyword_set(GSLFILE) then begin
		printf,lun,gslfile
		openw,lgsl,gslfile,/get_lun
		for i=0,nt-1 do printf,lgsl,shotno,times[i],form='(2x,i,1x,i)'
		close,lgsl
		free_lun,lgsl
                printf,lun,shotno,times[0],0,0,0
	endif else begin
		printf,lun,'0'		; good shot list file name ( 0=tty) ?
		if nt gt 1 then dt=times(1)-times(0) else dt=1
		printf,lun,shotno,times(0),dt,nt
	endelse
        if mode eq -5 then begin        ; Use mdsplus tree data instead of snapfile
            if n_elements(source_tree) eq 0 then source_tree='analysis'
            printf,lun,source_tree
            printf,lun,''
        endif
endif 
if mode eq 2 then begin
	printf,lun,nt
	for i=0,nt-1 do begin
		tim = times(i)
;		if n_elements(tim) eq 0 then tim=0.
;		if n_elements(tusec) eq 0 then tusec=0l
;		timin = 0.
;		tu = 0.
;		tims = long(tim)
;		if abs(tim-tims) ge 1.e-3 then tusec = long((tim-tims)*1000+.5) else tusec=0l
;		filhd = string(shotno,tims,form=forshot)
;		if tusec ne 0 then filhd = filhd + string(tusec,form='("_",i3.3)')
		filhd = filhd(shotno,tim)
		infile = key+filhd
		printf,lun,infile,form='(a)'
	endfor
endif
if (os eq 'unix') then printf,lun,'EOF'
if keyword_set(exit_msg) then case os of 
    'vms' : printf,lun,'write sys$output '+exit_msg
    else  : printf,lun,'echo '+exit_msg
endcase
if (os eq 'vms') then printf,lun,"$ EXIT" else 	printf,lun,'exit'
close,lun
free_lun,lun
;if (os eq 'unix') then spawn,'chmod +x '+comfile
if (os eq 'unix') then file_chmod,comfile,/a_exec
;
if (os eq 'vms') then spcmd='@'+comfile else spcmd='./'+comfile
if not keyword_set(nospawn) and not keyword_set(submit) then spawn,spcmd
if keyword_set(submit) then spawn,'submit '+comfile
; 
if keyword_set(debug) then stop,'Check it out'
cd,old_dir
return
end
