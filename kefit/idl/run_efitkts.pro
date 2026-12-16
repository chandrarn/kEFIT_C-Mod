; KEFIT-LOCAL: include removed (compiled by setup_kefit.pro): @~wolfe/idl/edit_arr.pro
; KEFIT-LOCAL: include removed (compiled by setup_kefit.pro): @user10:[wolfe.idl.cmod.efit]tail_pressure.pro
; KEFIT-LOCAL: include removed (compiled by setup_kefit.pro): @user10:[wolfe.idl.cmod.transport]nustar.pro
; KEFIT-LOCAL: include removed (compiled by setup_kefit.pro): @cmod$models:[mhd.analysis.efit.idl]efit_check
forward_function bs2gd
; KEFIT-LOCAL: include removed (compiled by setup_kefit.pro): @/usr/local/cmod/idl/GENIE/mlr_functions
; KEFIT-LOCAL: include removed (compiled by setup_kefit.pro): @/usr/local/cmod/idl/GENIE/neutron_rate
pro run_efitkts,shot,times,key=key,tree=tree,newtree=newtree,		$
	efit_shot=efit_shot,efit_root=efit_root,		$
	old=old,debug=debug,weight_der=weight_der,minsig=minsig,		$
	johm=johm,fspline=fspline,svdtol=svdtol,				$
	ppoly=ppoly,fpoly=fpoly,kppcur=kppcur,kffcur=kffcur,			$
	kppfnc=kppfnc,kfffnc=kfffnc,kpphord=kpphord,kffhord=kffhord,		$
	rzeroj=rzeroj,tension=tension,pptens=pptens,fftens=fftens,		$
	jboot=jboot,tail=tail,neo=neo,						$
	struc=struc,								$
	exe=exe,template=template,dir=dir,runefit=runefit,_extra=_extra,	$
	in1v=in1v,inwantv=inwantv,						$
        SAWTOOTH=sawtooth,SISAWTOOTH=SiSaw,SMOOTH=SmoothWidth,MAXPERIOD=MaxPeriod,  $
        FWTXXQ=fwtxxq,JWANTM=jwantm,FQSIW=fqsiw,NQWANT=nqwant,            $
        FWTQA=fwtqa,NOSAW_FWTQA=fwtqa_NoSaw,NOSAW_ERRORQ=errorq_NoSaw,                    $
        CUTIP=cutip,NORADIUS=NoRadius,                                    $
        HIREX_TI=hirex_ti,HIREX_COMB=hirex_comb,HIREX_REDGE=hirex_redge,        $
        TRANSP_TAIL=transp_tail,TRANSP_TREE=transp_tree,TRANSP_SHOT=transp_shot,$
        TRANSP_TI=transp_ti,TRANSP_RhoEDGE=transp_rhoedge,SGSCL_TI=sgscl_ti,    $
        TRANSP_NION=transp_nion,                                            $
        SGMN_TI=sgmn_ti,SG_TAIL=sg_tail,                                    $
	ppknti=ppknti,ffknti=ffknti,kedge=kedge,peedge=peedge,			$
	fixbdr=fixbdr,realr=realr,fwtxxj=fwtxxj,condin=condin,sigpr=sigpr,	$
        nocore=nocore,mode5=mode5,sigrbd=sigrbd,sigzbd=sigzbd,                  $
        Zeff=Zeff,Zimp=Zimp,Zmain=Zmain,Ztree=Ztree,Zsmooth=Zsmooth,            $
	fwtbdry=fwtbdry,fwtprei=fwtprei,errorq=errorq,mdsgreen=mdsgreen
;+
; Routine to generate a (set of) kfiles using thomson scattering data to constrain pressure
; and run the corresponding EFITs.
; Based on USE_XPED.PRO, which took Granetz's xray pedestal results.  
;
; Arguments:
;	shot 	->	LON	C-Mod shot #
;	times	->	FLTARR	time-slices (sec)
;
; Optional Keywords:
;	key	->	STR	prefix for k-filenames
;	tree	->	STR	name of tree. Defaults to 'analysis'
;	ts	->		If present and non-zero, use Thomson scattering position
;				and width.  
;	old	->	LON	if present and non-zero, kfilep is not called and an
;				existing k-file is used as a basis. 
;	weight_der ->		If present and non-zero, double the weight of points
;				in edge with high pressure gradients. 
;	johm	->	LON	If present and non-zero, use INWANT inputs to set
;				edge current density to something like an ohmic 
;				profile. If a value is specified, the amplitude of
;				the pededtal current is increased by that factor.
;	neo	->		If present and non-zero, and if johm!=0, then
;				use neoclassical resistivity, rather than Spitzer
;				to set pedestal current. Use Sauter formulation,
;				rather than Hinton,Hazletine.
;	jboot	->	FLTarr	If present and non-zero, include bootstrap current
;				in pedestal current; now using Sauter formulation,
;				instead of Hirshman/Hinton-Hazletine
;	rzeroj	->	FLT	If present and non-zero, determines radius at which 
;				SIZEROJ constraint on J+phi is applied. Defaults to
;				all zeros, which corresponds to surface average.
;	fspline ->	LON	if present and non-zero, use spline representation 
;				for FF' as well as P'. Default is polynomial basis (or
;				whatever is specified in template file.)
;	kppfnc,	->	Lon	If present, determines the basis function for pp'
;	kfffnc			and ff', respectively. Defaults to 6 for p', 0 for ff'.
;				Can be overridden by other keywords, e.g. fspline, ppoly,...
;	ppoly,	->	LON	If present and non-zero, then use polynomial basis for
;	fpoly			PPRIME and/or FFPRIM fitting. (k%%fnc=0)
;
;	kppcur,	->	LON	If present and nonzero, the number of terms in the 
;	kffcur			basis for PPRIME and FFPRIM; ignored for splines
;
;	svdtol	->	FLT	value of SVDTOL1 passed to kfile. Defaults to 5e-5
;
;	condin	->	FLT	value of CONDIN passed to kfile. Defaults to 1.e-6
;	in1v	->	STRUC	If present, an anonymous structure containing additional
;				IN1 namelist variables, which is appended to the IN1 
;				structure assembled in this routine.
;	inwantv	->	STRUC	If present, an anonymous structure containing additional
;				INWANT namelist variables, which is appended to the 
;				INWANT structure (optionally) assembled in this routine.
;	sigpr	->		If present and non-zero controls the setting of the
;				SIGPRE namelist input:
;				if n_elements(sigpr) == 1 and sigpr=1 then use values based on 
;					return from ts_pressure
;				if n_elements(sigpr) == 2, and sigpr[0]<0. OR
;				   n_elements(sigpr) == npress THEN SIGPRE=SIGPR
;	minsig	->	FLT	If present, minimum value of SIGPRE, in Pa. 
;	realr	->	LON	If present and non-zero, pressure profile points in pedestal
;				are input with RPRESS>0., i.e. in real space rather than 
;				flux space. Default is to use flux space coordinates based
;				on auto-EFIT calculation. 
;	runefit	->	LON	if present and non-zero, run EFIT for the valid slices. 
;	dir	->	STR	if present, directory in which to run EFIT. Defaults to current
;				working directory
;	struc	->	Struc	If present,an eqdsk-typr structure from which the equilibrium
;				information is obtained, instead of the MDSplus tree.
;	newtree	->	STR	If present, the name of the tree to receive the output, passed
;				in IN1 as mds_tree. Defaults to 'EFIT01'
;	efit_root->	STR	If present, the value of efit_root passed in IN1
;	efit_shot->	STR	If present, the shot number for newtree (mds_tree) passed in IN1
;       mode5 ->        LON     Set to -5 get settings for kfile generation
;                               from tree, set to +5 to use snap
;                               file. Defaults to mode5=-5
;                               If mode5 eq 0 then skip calling efit to
;                               prepare new kfiles
;       co2                     If present and non-zero, use /co2 switch in
;                               call to get_ts_pressure to force TS density line
;                               integral to match tci
;       SAWTOOTH ->     STR     Source for sawtooth inversion radii. Valid
;                                 values are "XRAY" and "ECE"
;       SISAWTOOTH<->   Fltarr(nt)  Values of normalized Psi corresponding to the
;                                   sawtooth inversion radius
;       SMOOTH    ->    Long     Number of sawteeth over which to smooth
;                                (median filter). Default=3.
;       MAXPERIOD ->    FLT      Maximum time interval (sec) between
;                                sawteeth. Pairs of teeth outside this limit
;                                demarcate intervals for which the NOSAW
;                                parameters are used. Default=0.1
;       FWTXXQ    ->    FLT      Weight on fitting q=FQSIW at nominal
;                                inversion radius in EFIT. Default=1.0
;       JWANTM    ->    Long     EFIT iteration on which to begin QSIW fit. Default=1
;       FQSIW     ->    FLT      Value of q at inversion surface. Default=1.0
;       NQWANT    ->    Long     Number of surfaces to match. Default=1, set
;                                to 0 to turn off QSIW fitting in EFIT
;       FWTQA     ->    FLT      Weight on fitting axial q during sawtooth
;                                intervals. Default = 0.
;       ERRORQ    ->    FLT      Uncertainty in axial q during
;                                sawtooth intervals. Defaults to 0.3
;       NOSAW_FWTQA ->  FLT      Weight on fitting axial q during NOSAWTOOTH
;                                intervals. Default=1.
;       NOSAW_ERRORQ -> FLT      Uncertainty in axial q during NOSAWTOOTH
;                                intervals. Default=1.
;       NORADIUS   ->   logical  If present and nonzero, no fitting of
;                                inversion radii is performed (NQWANT=0)
;       hirex_ti ->     Logical If present and non-zero, use hirex_sr data for
;                               ion temperature
;       hirex_comb->    Flt     Psinorm value at which the H-like and He-like
;                               ion temperature profiles are
;                               combined. Defaults to 0.3
;       hirex_redge->   FLT     Rmid value from which the hirex Ti profile is
;                               extrapolated to zero. Defaults to .87
;       TRANSP_tail  ->  Logical If present and non-zero, use transp
;                               calculation for the tail pressure instead of 
;                               calling tail_pressure
;       TRANSP_TI   ->  Logical If present and non-zero, take the Ion
;                               Temperature from the specified TRANSP tree and
;                               shot. 
;       TRANSP_RhoEDGE->  Flt   Rho value from which the Ti is set equal to
;                              (Te>Ti)
;       TRANSP_NION ->  Logical If present and non-zero, take the ion density 
;                               from the TRANSP tree. Overrides the Zeff calculation
;       SGSCL_TI,SGMN_TI -> FLT Set sig_ti= sgscl_ti*ti + sgmn_ti (TRANSP
;                               input only). Defaults to 0.05,100.
;       SG_TAIL     ->  FLT     Error bar to be applied to TRANSP tail
;                               pressure. Defaults to 0.2
;       TRANSP_tree ->  STR     name of transp tree from which to get minority
;                               ion pressure; defaults to 'transp'
;       TRANSP_shot ->  LONG    Shot number for TRANSP tree; defaults to shot
;                               (which will be wrong for the tree 'transp')
;       Zeff        -> FLT or   If present and non-zero, indicates that ion depeltion
;                      String   is to be calculated and used in the ion
;                               pressure term. The source of the Zeff used in
;                               the calculation depends on the value of the
;                               keyword:
;                                   If a scalar float (or fltarr(nt)) is
;                                      provided, those values will be used
;                                      directly.
;                                   If a string is provided, it is interpreted
;                                       as an MDSPlus path to a signal containing
;                                       the Zeff data, in which case the
;                                       signal is interpolated onto the
;                                       requested timebase.
;                                   NOTE that if /Zeff is provided, this will be
;                                   interpreted as Zeff=1.0, probably not what
;                                   is intended. 
;       Zimp         -> FLT         Charge state of "average" impurity
;                                   ion. Defaults to 8.
;       Zmain        -> FLT         Charge state of majority ion. Default=1.0
;       ZTREE        -> STRING      Name of MDSplus tree to use when Zeff is
;                                   given as a path name. Defaults to 'spectroscopy'
;       Zsmooth       -> LONG or    Smoothing interval for Zeff values. If
;                                   Zsmooth is an integer gt 1 then number of
;                                   points; if Float lt 1. then time in sec
;                             
;                        FLOAT        
;
;  Revisions 
;	000706 	Created out of run_efped -smw
;	200707 	Put back NEWTREE,EFIT_ROOT keywords, eliminate new_tree argument
;	200719 	Put most template entries into IN1 structure, eliminate default template.
;		 Replaced ts_pressure with ts_presst (eliminate multiple mdsopen's)
;	000721 	Use Spitzer resistivity and TS temperatures for JOHM option
;	000725 	Added MDSGREEN keyword
;	000726 	Use exe executable for mode 5 call (Why not?)
;		Write invoking command line to \top:comments		
;		Change default value for fwtxxj to 0.1, based on recent results.
;	000728	Use co2 keyword in call to ts_presst
;	000802	Add TAIL keyword
;	000807	Modify ti profile handling - still bogus!
;		Include neoclassical resistivity, bootstrap current calculation (Sauter formulation).
;	000808	Default times to overlap of TS timebase and good efit times.
;		Relax condition on equal interval sequence to 100usec (from 10),while specifying times to 10usec
;		Eliminate intermediate kfile, use TEMPLINES keyword in EDIT_KFILE
;	000816	Add weight (fwtpre) to high derivative points in edge
;	010220	Change ffknt selection with keyword KEDGE
;	010308	Fix fixbdr option not to put LCFS in the core TS points
;		While I'm at it, change the default on fwtbdry=0.5
;	010313	Add ppoly,fpoly,kppcur,kffcur keywords
;	010509	Change default exe to public version
;	010627  Modified for Linux - smw
;      20080220 Added nocore keyword
;      20100928 Change to get_ts_pressure routine to pick up YAG_NEW TS data
;      20100929 Remove templines default, make kcgama, kcalpa depend on kfffnc kppfnc
;      20101005 Modify kzeroj logic to test kppfnc
;               Fix default for kfffnc
;      20110803 Add _extra to call to tail_pressure (use for VOLFRAC,ABSFRAC)
;               Change granularity on uniform times from 10usec to 1usec?
;               Add mode5 keyword
;      20110804 Add sig[rz]bd keywords
;      20110808 Increase sigma on tail pressure to 20%
;      20111018 Remove forced use of /co2 in call to get_ts_pressure, allow as
;               part of _extra
;      20111101 Add options to use Ti from HIREX_SR, using mlr's routine, and
;               to get the tail pressure from TRANSP
;      20111102 Add Zeff calculation for ion pressure term.
;               Incorporate qwant=1 constraint from run_efitsaw.pro
;      20120308 Fix syntax of create_struct() call in sawtooth section
;      20120309 Fix bad default on cp at line 484
;               Skip running mode5 efits if mode5 eq 0
;      20130806 Add option to get Ti from TRANSP tree
;      20130807 Add option to get Nion from TRANSP tree
;      20130808 Bugfix: force in1 namelist to include kffcur when kfffnc=0
;      20140108 Bugfix: set default value of sg_tail when ~transp_tail && logical_true(tail)
;                Add forward_function bs2gd to fix error in mlr library spec
; Revisions to run_efped
;	022400	Changed to use Thomson scattering profiles - DM
;	010110	Add tree keyword; also, newtree,efit_root,efit_shot
;	990923	Force ffknt0=ppknt0; change SVDTOL1 default to 5e-5;
;		 add SLOPE keyword, add tension keyword
;	980701	Created based on USE_XPED.PRO - smw
;
; Revisions to USE_XPED:
;	980519	Created	-smw
;	980521	Modified to use new version of EDIT_KFILE, Keyword IN1.
;	980528	Go back to fixed interior knots, data-localized edge knots
;	980601	Added FSPLINE and SVDTOL keywords
;	980624	Added DIR keyword (to fix default in SPAWN_EFITK to SYS$SCRATCH)
;	980629	Added FLAT keyword
;	980630	Added filetime test to GET_EQDSK_VALS call
;	980715	Added JBOOT keyword
;-
os = !version.os_family
if n_params() lt 1 then message,'Must specify shot.'
if n_elements(key) eq 0 then key='q'
if n_elements(exe) eq 0 then exe='cmod$models:[mhd.analysis.efit.axp]efitd6565.exe'
;if n_elements(template) eq 0 then template='user9:[mossessian.efit]infile_edge.dat'
if n_elements(svdtol) eq 0 then svdtol=5.e-5
if n_elements(condin) eq 0 then condin=1.e-6
if n_elements(sigpr) eq 0 then sigpr=[-0.05,1000.]
if n_elements(dir) eq 0 then if (!version.os_family eq 'vms') then dir='[]' else dir='.'
if n_elements(tension) eq 0 then tension=5.
if n_elements(newtree) eq 0 then newtree='efit01'
if n_elements(mdsgreen) eq 0 then mdsgreen=1
if n_elements(efit_root) eq 0 then efit_root='\'
if n_elements(efit_shot) eq 0 then efit_shot=shot
if not keyword_set(fwtxxj) then fwtxxj=0.1
if n_elements(jboot) ne 0 then begin
	neo=1
	if n_elements(johm) eq 0 then johm=1
endif
if n_elements(kfffnc) eq 0 then kfffnc=0
if keyword_set(ppoly) then begin
	kppfnc=0
	if n_elements(kppcur) eq 0 then kppcur=3
endif
if keyword_set(fpoly) then begin
	kfffnc=0
	if n_elements(kffcur) eq 0 then kffcur=3
endif
if n_elements(kppfnc) eq 0 then kppfnc=6
if (kppfnc eq 7) then begin
	if (n_elements(kpphord) eq 0) then kpphord=11
	if (n_elements(kppcur) eq 0) then kppcur=4
endif
if (kppfnc le 1) then if (n_elements(kppcur) eq 0) then kppcur=3
;
if n_elements(tree) eq 0 then tree='analysis' ; This is the EFIT input tree.
if ~n_elements(mode5) then mode5 = -5         ; allow input of mode5=0 (to keep from re-running efit)
if keyword_set(sawtooth) then begin
   if ~n_elements(fqsiw) then fqsiw=1.0
   if ~n_elements(fwtxxq) then fwtxxq=1.0
   if ~n_elements(nqwant) then nqwant=long(~keyword_set(NoRadius))
   if ~n_elements(jwantm) then jwantm=1
   if (size(sawtooth,/TNAME) ne "STRING") then sawtooth="ece"
   if ~n_elements(SmoothWidth) then SmoothWidth=3
   if ~n_elements(MaxPeriod) then MaxPeriod=.1 ; Maximum interval between teeth
   if ~n_elements(fwtqa) then fwtqa=0.
   if ~n_elements(fwtqa_NoSaw) then fwtqa_NoSaw=1.
   if ~n_elements(errorq_NoSaw) then errorq_NoSaw=1.0
   if ~n_elements(nqwant_NoSaw) then nqwant_NoSaw=0
   if ~n_elements(errorq) then errorq=0.3
endif
if keyword_set(hirex_ti) then begin
   if n_elements(hirex_comb) eq 0 then hirex_comb=0.3
   if n_elements(hirex_redge) eq 0 then hirex_redge=0.87
endif
if keyword_set(transp_tail) then begin
   if n_elements(transp_tree) eq 0 then transp_tree='transp'
   if n_elements(transp_shot) eq 0 then transp_shot=shot
   if ~n_elements(sg_tail) then sg_tail=0.2
endif
if keyword_set(tail) && ~n_elements(sg_tail) then sg_tail=0.2
if keyword_set(transp_ti) then begin
   if ~n_elements(transp_tree) then transp_tree='transp'
   if ~n_elements(transp_shot) then transp_shot=shot
   if ~n_elements(transp_rhoedge) then transp_rhoedge=0.8
   if ~n_elements(sgscl_ti) then sgscl_ti=0.05
   if ~n_elements(sgmn_ti) then sgmn_ti = 100.
endif
if keyword_set(transp_nion) then begin
   if ~n_elements(transp_tree) then transp_tree='transp'
   if ~n_elements(transp_shot) then transp_shot=shot
endif
if keyword_set(Zeff) then begin
   if n_elements(Zimp) eq 0 then Zimp=8.
   if n_elements(Zmain) eq 0 then Zmain=1.
endif
kbolt= 1.6022e-19
nt=n_elements(times)
ntIn = nt
if nt eq 0 then begin
	mdsopen,'electrons',shot,/q,stat=ostat
	if not (ostat and 1) then message,"Fatal Error - Can't open Electrons tree for shot #"+string(shot)
	timbase=mdsvalue('\top.yag.results.details:timebase',/q,stat=tstat)
	if not (tstat and 1) then message,"No Thomson Scattering data for shot #"+string(shot)
	gefit=efit_check(tefit,ntefit,shot=shot,tree=tree)
	if ntefit eq 0 then message,"No valid EFIT data in tree "+tree+"_"+strtrim(string(shot),2)
	times=timbase[where(timbase gt min(tefit,max=maxt) and timbase lt maxt,nt)]
	if nt eq 0 then message,"No valid timeslices for shot #"+string(shot)
endif
tsec=times
time=long(times/.001+.5) 	;efit and edit kfile take time in msec
tseq=0
if nt gt 2 then begin		;try to use a uniform sequence
	dt0=(long((shift(times,-1)-times)*1.e6+.5))
	if n_elements(uniq(dt0/10)) le 2 then begin
		tt0 = long(times[0]*1.e6+.5)
		time=(tt0 + lindgen(nt)*dt0[0])/1000.
		tseq=1
	endif
endif
newkey=key+'x'

if not keyword_set(old) then begin

;	Run EFIT to generate kfile; if mode5 eq 0 skip this and assume
;	it's already done
   if mode5 ne 0 then begin
	if nt le 2 or tseq ne 0 then begin
		spawn_efitk,shot,time,mode=mode5,exe=exe,dir=dir,tree=tree
	endif else for it=0,nt-1 do spawn_efitk,shot,time[it],$
					mode=mode5,exe=exe,dir=dir,tree=tree
     endif
; stuff kinetic pressure data into a previously
; generated kfile. 
; 
; Procedure
;	Read the template file
;	Get the ZPRESS, rpress and press from TS
;	For each element of times
;		Generate a pressure profile 
;		Generate a standard file header using shotno and times(i)
;		Read in the lines from the previously generated kfile using READ_ARR
;		Find the end of the IN1 namelist
;		Append the template file 
;		Append lines specifying RPRESS,PRESSR,ZPRESS
;		Write out a new kfile, using the initial character specified in KEY if available 
;		(WRITE_ARR)
;


	if shot le 999999 then forshot='(i6.6,".",i5.5)' else if shot lt 1000000000 then forshot='(i9.9,".",i5.5)' else $
	forshot='(i10.10,".",i5.5)'

	if n_elements(template) ne 0 then templines = read_arr(template,err) 
;	else begin
;		templines=['   calpa=324*0.,','   cgama=324*0.,']
;	endelse

	mdsopen,tree,shot
	rmidt = mdsvalue('_rmid=\efit_rmid')
	volpt = mdsvalue('\efit_fitout:volp')
	tefit = mdsvalue('dim_of(_rmid)')
	cpasmat=mdsvalue('\efit_aeqdsk:cpasma')
	areat = mdsvalue('\efit_aeqdsk:areao')/1.e4
	sidot= mdsvalue('deriv(\efit_aeqdsk:sibdry)')
	rgeom = mdsvalue('\efit_aeqdsk:rout')/100.
	qpsi = mdsvalue('\efit_geqdsk:qpsi')
	fpol = mdsvalue('\efit_geqdsk:fpol')
	sib=mdsvalue('\efit_aeqdsk:sibdry')
	si0=mdsvalue('\efit_aeqdsk:simagx')
	bzero=mdsvalue('\efit_geqdsk:bcentr')
	mdsclose,tree,shot
;
	nw = (size(rmidt))[2]   	;number of efit flux surfaces
        xxx = findgen(nw)/(nw-1)
        if not keyword_set(nocore) then $
	get_ts_pressure,shot,tsec,rpresst,zpresst,pressrt,sigpress_tst,	$
		rmidpress=rmidpresst,rhopress=rhopresst,x0=x0t,		$
		zsep50=zsep50t,npress=npresst,te_ts=tet,den_ts=dent,	$
		sigt_ts=sigt_tst,sigd_ts=sigd_tst,TREE=tree,		$
		_extra=_extra

; 	Get pedestal parameters from the electrons tree directly
	if keyword_set(kedge) then begin
		peEdge=fltarr(nt)
		ped_width=peEdge
		ped_pos=peEdge
                xth_tree= (shot lt 1000000000l) ? 'edge' : 'electrons'
                mdsopen,xth_tree,shot
		ped_times=mdsvalue('_pedge=\PE_HEIGHT,dim_of(_pedge)',/q,stat=pstat)
		nped=n_elements(ped_times)
		if (nped ne 0) and pstat then begin
			pee=mdsvalue('_pedge')*1.6e-19
			pew=mdsvalue('\pe_width')*1.e-3
			pep=mdsvalue('\pe_pos_abs')
			mdsclose,xth_tree,shot
			for ip=0,nt-1 do begin
				ipi=(where(abs(ped_times-times[ip]) le .0005,npi))[0] ; Times may not be exact?
				if npi gt 0 then begin
					peEdge[ip]=pee[ipi]
					ped_width[ip]=pew[ipi]
					ped_pos[ip]=pep[ipi]
				endif
			endfor
		endif
;		iped = find_in(ped_times,times)
;		peEdge[iped]=mdsvalue('_pedge')*1.6e-19
;		ped_width[iped] = mdsvalue('\ELECTRONS::PE_WIDTH')*1.e-3
;		ped_pos[iped] = mdsvalue('\ELECTRONS::PE_POS_ABS')
	endif
;
	; Get the central ion temperature, if available.
; The way this routine deals with the ion temperature is really kludgy,
; and I'm not going to make it better by sticking in new stuff, but
; here goes...
        if keyword_set(hirex_ti) then begin
           load_tinew_tree_data,shot,ti_hirex,r_hirex,t_hirex,REDGE=hirex_redge,COMB=hirex_comb,TIERR=tierr
; ti_hirex is in keV and is a fltarr(n_elements(r_hirex),n_elements(t_hirex)) 
; Need to map the times and interpolate one way or the other. Everything else
; uses the TS locations and times. 
           ti_hirex = 1000.*ti_hirex ; Put it in eV, to match the Tet values
           tierr = 1000.*tierr
           it_hirex = lonarr(nt)
           ti_prof_map = fltarr(max(npresst),nt)
           tierr_map = ti_prof_map
           for i=0,nt-1 do begin ; find the closest hirex times
              dummy = min(abs(tsec[i]-t_hirex),imin)
              it_hirex[i] = imin
              ti_prof_map[0,i] = interpol(ti_hirex[*,it_hirex[i]],r_hirex,rmidpresst[0:npresst[i]-1,i])
              tierr_map[0,i]=interpol(tierr[*,it_hirex[i]],r_hirex,rmidpresst[0:npresst[i]-1,i])
              iedge = where(rmidpresst[0:npresst[i]-1,i] ge hirex_redge,nedge)
              if nedge ne 0 then begin
                 ti_prof_map[iedge,i] = tet[iedge,i] ; Set the pedestal ti=te, instead of going to zero
                 tierr_map[iedge,i] = sigt_tst[iedge,i]
              endif
           endfor
           if keyword_set(debug) then stop,'In HIREX section'
        endif
        if keyword_set(transp_ti) then begin
           MdsOpen,transp_tree,transp_shot,STATUS=oTransp
           if not (oTransp and 1) then begin
              print,'Error opening Transp Tree'
              transp_ti=0L
           endif else begin
              ti_transp = MdsValue('_ti=\two_d:ti')
              rho_transp = MdsValue('dim_of(_ti,0)')
              t_transp = MdsValue('dim_of(_ti,1)')
              rmaj_transp = MdsValue('\transp::top.mapping:x_to_r')/100.
              MdsClose,transp_tree,transp_shot
              it_transp = lonarr(nt)
              ti_prof_map = fltarr(max(npresst),nt)
              tierr_map = ti_prof_map
              for i=0,nt-1 do begin
                 dummy = min(abs(tsec[i]-t_transp),imin)
                 it_transp[i]=imin
                 ti_prof_map[0,i]= interpol(ti_transp[*,it_transp[i]],rmaj_transp[*,it_transp[i]],$
                                            rmidpresst[0:npresst[i]-1,i])
                 tierr_map[0,i] = (sgscl_ti*ti_prof_map[*,i]) > sgmn_ti
                 iredge = value_locate(rho_transp[*,it_transp[i]],transp_rhoedge) ; could do this once
                 iedge = where(rmidpresst[0:npresst[i]-1] ge rmaj_transp[iredge,it_transp[i]],nedge)
                 if nedge ne 0 then begin
                    ti_prof_map[iedge,i] >= tet[iedge,i]
                    tierr_map[iedge,i] >= sigt_tst[iedge,i]
                 endif
              endfor
;              if keyword_set(debug) then stop,'In Transp_TI section'
           endelse
        endif
	mdsopen,'particles',shot,/q,stat=pstat
	ti0=1000.*mdsvalue('_ti0=\particles::top.neutrons.global.results:ion_temp',/q,stat=tistat)
	if tistat then begin
		tti0=mdsvalue('dim_of(_ti0)')
		ittt=locate(tti0,times)
		ti0=ti0[ittt]
	endif
	if pstat then mdsclose,'particles',shot
; Get Zeff information, if required, for dealing with ion denstity 
        if keyword_set(Zeff) then begin
           if size(Zeff,/TNAME) eq 'STRING' then begin ; Must be a path
              if ~keyword_set(Ztree) then begin
                 tree_pos = StrPos(StrUpcase(Zeff),"::")
                 if tree_pos gt 0 then begin ;  Path includes tree name
                    slash_pos = StrPos(StrUpcase(Zeff),"\")
                    if slash_pos ge 0 then Ztree=StrMid(Zeff,slash_pos+1,tree_pos-slash_pos-1) $ 
                    else message,'Error -- must specify Ztree or full pathname for Zeff'
                 endif
              endif
              MdsOpen,Ztree,shot,STATUS=openZ,/QUIET
              if not (openZ and 1) then message,'Error opening ',Ztree,' to evaluate Zeff'
              ZeffValue = MdsValue('_zeff='+Zeff,STATUS=zstat,/QUIET)
              if not (zstat and 1) then message,'Error evaluating ',Zeff
              Ztimes = MdsValue('dim_of(_zeff)')
              if keyword_set(Zsmooth) then begin
                 if Zsmooth gt 1 then ZeffValue = smooth(ZeffValue,Zsmooth) else begin
                    iZsmooth = round(Zsmooth/(Ztimes[1]-Ztimes[0]))
                    ZeffValue = smooth(ZeffValue,iZsmooth)
                 endelse
              endif
           endif else ZeffValue = Zeff ; Use the input value (assume it's numeric)
           nZeff = n_elements(ZeffValue)
           if nZeff gt 1 then begin
              Zefft = interpol(ZeffValue,Ztimes,times)
           endif else Zefft = replicate(ZeffValue,nt)
           DenFact_Main = (Zimp-Zefft)/Zmain/(Zimp-1)
           DenFact_ions = ((Zimp^2-Zmain-Zefft*(Zimp-Zmain))/Zmain/Zimp/(Zimp-1)) > 0.
        endif else begin        ; End of Zeff input - Zefft contains the values of Zeff at t=times
           Zefft = replicate(1.,nt)
           DenFact_Main = keyword_set(Zmain) ? 1./Zmain : 1.
           DenFact_ions = replicate(DenFact_Main,nt)
        endelse
        if keyword_set(transp_nion) then begin ; Get ion density from transp tree, ignore Zeff setting even if present
           MdsOpen,transp_tree,transp_shot,/QUIET,STATUS=trstat
           if not (trstat and 1) then begin
              print,'Error opening transp tree for ion density'
           endif else begin
;             Transp stores the ion density, etc, as 2D, that is the
;             DenFact_ions has a profile rather than just a time history. Need
;             to force this into the formalism below that uses factor and DenFact_Ions
              den_ions_transp = MdsValue('_ni=\TRANSP::TOP.OUTPUTS.TWO_D:NI')*1e6  ; transp density is /cm^3
              t_transp = MdsValue('dim_of(_ni,1)')
              rmaj_transp = MdsValue('\transp::top.mapping:x_to_r')/100.
              dion_prof_map=fltarr(max(npresst),nt)
              for i=0,nt-1 do begin
                 dummy = min(abs(tsec[i]-t_transp),imin)
                 it_transp[i]=imin
                 dion_prof_map[0,i] = interpol(den_ions_transp[*,it_transp[i]],rmaj_transp[*,it_transp[i]],$
                                               rmidpresst[0:npresst[i]-1,i])
              endfor
           endelse
        endif
	cp = replicate(2.,nt)           ; cp is used in factor iff ~ti_hirex for TEMPERATURE ratio
        if (tistat and 1) then begin
           iti= where(ti0 gt 0.,nti)
           if nti ne 0 then cp[iti] = (1.+ti0[iti]/reform(tet[0,iti])) ; Scale by central ion temp, if available
        endif
;;;???        cp = 1.+cp          ; cp is ratio of total thermal central temperature to Te0. Deal with ion density below.
; Use sawtooth inversion radius to constrain q=1 locus
        if keyword_set(sawtooth) then begin
           if strpos(strupcase(sawtooth),'XRAY') ge 0 then begin
              mdsopen,'analysis',shot
              axray = mdsvalue('_strad=\top:xray:st_radius',STATUS=stat,/QUIET)
              if not (stat and 1) then message,'Error getting Xray sawtooth inversion radius for shot '+string(shot)
              txray = mdsvalue('dim_of(_strad)')
              rcent = mdsvalue('_rcent=\top:xray:rcentroid')
              tcent = mdsvalue('dim_of(_rcent)')
              rxray = interpol(rcent,tcent,txray)+axray
              rminv = median(rxray,SmoothWidth)
              tinv = txray
              mdsclose,'analysis',shot
           endif else begin
              ece_st_radius,shot,st_rmid,tinv,DEBUG=debug
              rminv = median(st_rmid,SmoothWidth)
           endelse
           ntinv = n_elements(tinv)
           SiSaw = fltarr(ntinv)
           for i=0,ntinv-1 do begin
              dum = min(abs(tinv[i]-tefit),itefit)
              SiSaw[i] = interpol(xxx,reform(rmidt[itefit,*]),rminv[i])
           endfor
;
        tSawOn = tinv[0]
        tSawOff = tinv[ntinv-1]
        nSawInt = 1
        if n_elements(MaxPeriod) ne 0 then begin
           dtSaw = tinv[1:*]-tinv
           iGap = where(dtSaw gt MaxPeriod,nGap)
           if nGap ne 0 then begin
              tSawOff=[tinv[iGap]+MaxPeriod,tSawOff]
              tSawOn= [tSawOn,tinv[(iGap+1)<(ntinv-1)]]
              nSawInt += nGap
           endif
        endif
        idxSaw = bytarr(nt)
        siwant = fltarr(nt)
        for i=0,nSawInt-1 do idxSaw or= (tsec ge tSawOn[i] and tsec le tSawOff[i])
        ok_times = where(idxSaw,nok,comp=NoSaw_times,ncomp=nNoSaw)
        if nok ne 0 then siwant[ok_times] = 1.<interpol(SiSaw,tinv,tsec[ok_times])>0.
     endif
;

        if keyword_set(neo) then begin ; Need to get surface contours to evaluate ftrap?
		ft=fltarr(nw,nt)		; Test this procedure, compare sqrt(2*eps)
		epsilon = ft
		bdotb=fltarr(nw,nt)
		efit_psicont,xcont,ycont,ncont,tcont,tree=tree,shot=shot,time=times
		sn=size(xcont)
		sn0=sn[1]
		nlambda=101l
		for it=0,nt-1 do begin
			ncc=ncont[*,it]
			test=bytarr(sn0,nw)
			for ii=0,nw-1 do test[0:ncc[ii]-1,ii]=1b
			index=where(test,nindx)
			xcci=(xcont[*,*,it])[index]
			ycci=(ycont[*,*,it])[index]
			pdum=efit_rz2psi(xcci,ycci,tcont[it],bz,br)
			bpp=sqrt(bz^2+br^2)
			dum=min(abs(times[it]-tefit),itefit)
			bdotb[0,it]=(fpol[itefit,0]/xcci[0])^2
			for ii=1,nw-1 do begin
				indii=where(index/sn0 eq ii)
				xcc = xcci[indii]
				ycc = ycci[indii]
				bpmag=bpp[indii]
				btmag=fpol[itefit,ii]/xcc
				bmod=sqrt(bpmag^2+btmag^2)
				dlpbp=sqrt((shift(xcc,-1)-xcc)^2+(shift(ycc,-1)-ycc)^2)*2./(shift(bpmag,-1)+bpmag)
				sum0 = total(dlpbp)
				bmoda=max(bmod)
				h=bmod/bmoda
				sum=total(dlpbp*h^2)
				hsqav=sum/sum0
				bdotb[ii,it]=hsqav*bmoda^2
				ds=1./(nlambda-1)
				s = findgen(nlambda)*ds
				pv=s/(sqrt(1.-s#h)#dlpbp)*sum0
				ft[ii,it]=1.-0.75*hsqav*integ(s,pv,/v)
				xmin=min(xcc,max=xmax)
				epsilon[ii,it]=(xmax-xmin)/(xmax+xmin)
			endfor
		endfor
	endif

	sigma0 = 2./(1.03e-4*15)	; Coefficient for spitzer resistivity
	if keyword_set(tail) then begin
           if ~keyword_set(transp_tail) then begin
              ptail=tail_pressure(dent,tet,shot=shot,time=times,TREE=tree,rho=rhopresst,_extra=_extra)
           endif else begin
              MdsOpen,transp_tree,transp_shot
              umin_par = MdsValue('_uminpa=\two_d:uminpa')*1e6 ; Transp energy density is J/cm^3
              umin_perp = MdSValue('\two_d:uminpp')*1e6
              rmaj_transp = MdsValue('\TRANSP::TOP.MAPPING:X_TO_R')/100.
              t_transp = MdsValue('dim_of(_uminpa,1)')
              MdsClose,transp_tree,transp_shot
              it_transp = lonarr(nt)
              ptail = fltarr(max(npresst),nt)
              for i=0,nt-1 do begin
                 dummy = min(abs(tsec[i]-t_transp),imin)
                 it_transp[i]=imin
                 ptail[0,i] = interpol((umin_par+umin_perp)[*,it_transp],rmaj_transp[*,it_transp],rmidpresst[0:npresst[i]-1,i])/1.5
              endfor
           endelse
        endif
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
;; Begin loop over times	    ;;
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
if nt ne 0 then for i=0,nt-1 do begin

;For each time point put pressure profile into its k-file

	nr = npresst[i]
	rhopress=rhopresst[0:nr-1,i]
	qq=where(rhopress le 1.0,np) 	; Eliminate external points (used to be done in fit_pressure)
	nr=(np+1)<nr			; Exclude all but one external point
	rhopress=rhopress[0:nr-1]
	te=tet[0:nr-1,i]
	den=dent[0:nr-1,i]
        if keyword_set(transp_nion) then begin
           den_ions = dion_prof_map[0:nr-1,i]
           den_fact = den_ions/den
        endif else begin
           den_fact = replicate(DenFact_ions[i],nr)
           den_ions = den*den_fact
        endelse
        
; Change handling of Ti profile in CP. Formerly, just a constant multiplier.
; Now scale ti/te with tauei.
; 
	tauei= tau_eq(den,te)
        if ~keyword_set(ti_hirex) and ~keyword_set(ti_transp) then begin 
           factor=2.+(cp[i]-2.)*tauei/tauei[0]
           factor = 1 + (factor-1)*den_fact
           sigpress_ts=factor*sigpress_tst[0:nr-1,i] ; this may be wrong for nion ne ne ??
        endif else begin
           factor = 1.+den_fact*ti_prof_map[0:npresst[i]-1,i]/(te>0.01)
           sigd_ions = den_fact*sigd_tst[0:nr-1,i]/1e20
;           den_ions = DenFact_ions[i]*den
           sigpress_ti = 1e20*kbolt*sqrt((den_ions/1e20*tierr_map[0:nr-1,i])^2+(ti_prof_map[0:nr-1,i]*sigd_ions)^2)
           sigpress_ts = sqrt(sigpress_tst[0:nr-1,i]^2+sigpress_ti^2)
        endelse
;	pressr=cp[i]*pressrt[0:nr-1,i]	; Note that ts_pressure is just the electrons
	presse = pressrt[0:nr-1,i]
	pressr=factor*presse
;
	if keyword_set(tail) then begin
		pressr=pressr+ptail[0:nr-1,i]
		sigpress_ts=sigpress_ts+sg_tail*ptail[0:nr-1,i]	; Take 20% error on tail pressure 
	endif
	if keyword_set(realr) then rpress=rpresst[0:nr-1,i] else rpress=(-rhopress)
	zpress=zpresst[0:nr-1,i]
	rmidpress=rmidpresst[0:nr-1,i]
	x0 = x0t[i]>0.85
;	rsep = rsept[i]
	zsep50=zsep50t[i]
;
;
	sigma_sp = sigma0*te^1.5
;
	tmsec = time(i)
	if n_elements(tmsec) eq 0 then tmsec=0.
	if n_elements(tusec) eq 0 then tusec=0l
	tims = long(tmsec)
	if abs(tmsec-tims) ge 1.e-3 then tusec = long((tmsec-tims)*1000+.5) else tusec=0l
	filhd = string(shot,tims,form=forshot)
	if tusec ne 0 then filhd = filhd + string(tusec,form='("_",i3.3)')
	dummy = min(abs(tefit-tsec[i]),itefit)	; Get the closest EFIT time to the current slice
	rmid = reform(rmidt[itefit,*])
	volp = reform(volpt[itefit,*])
	ephi = -sidot[itefit]/rgeom[itefit]	; Surface Loop voltage/(2pi R)
	jnorm = (cpasmat[itefit]/areat[itefit])
	sidif= (sib-si0)[itefit]

	ix0=locate(rhopress,x0(0))
	ix1 = (locate(rhopress,.5)+1)<(nr-1)
	rpsi=rhopress
	xxx = findgen(nw)/(nw-1)
	v2 = spline(xxx,volp,rpsi)	; v2 are the volume elements of new RPRESS
	qval=spline(xxx,qpsi[itefit,*],rhopress)
	if keyword_set(neo) then begin
		eps=spline(xxx,epsilon[*,i],rhopress)
		ftk=spline(xxx,ft[*,i],rhopress)
		b2=spline(xxx,bdotb[*,i],rhopress)
	endif
	fpolj=spline(xxx,fpol[itefit,*],rhopress)

	if keyword_set(kedge) then if (peEdge[i] gt 0.) then begin
		pp=spline(rmid,xxx,ped_pos[i])
		ped_width[i]=pp-spline(rmid,xxx,ped_pos[i]-ped_width[i])
		ped_pos[i]=pp
		peEdge[i]=2.*peEdge[i]
	endif
	if keyword_set(johm) then begin
		sizeroj = rpsi[ix1:*]
		sizeroj = sizeroj[where(sizeroj le 1.,kzeroj)]
	endif
; Now set up new PPKNT locations. Must have KPPKNT le 18. 
; I now want to try using fixed interior knots, and about 4 or 5 in the edge
	
	ppknt0= [0.,.3,1.]		; An initial set
	if keyword_set(kedge) then begin
		if (kppfnc ge 6) && (kzeroj gt 0) then ppkntx=[0,sizeroj[0],1.] else ppkntx=ppknt0
	endif
	if n_elements(pptens) eq 0 then pptens = tension
	kppknt0=n_elements(ppknt0)
	kppkntm = nr < 18
	d = (deriv(rpsi,pressr))/sidif
	d2 = (deriv(rpsi,d))/sidif
	ppknt_e=[.91,.92,.93,.94,.95,.96,.97,.98,.99]

	if nr gt 4 then begin
	dum=min(d(4:*),i1)
	ppknt1=rpsi(i1+4)
	dum=min(d2(4:*),i2)
	ppknt2=rpsi(i2+4)
	delta=ppknt1-ppknt2
	ppknt3=ppknt1-2.*delta
;	ppknt_e=[ppknt1,ppknt2,ppknt3]
	endif

	if n_elements(ppknti) eq 0 then begin
		ppknt=[ppknt0,ppknt_e] 		
		if keyword_set(kedge) then if (peEdge[i] gt 0.) then ppknt=ppkntx
	endif else ppknt=ppknti
	ppknt = ppknt[uniq(ppknt,sort(ppknt))]
;	print,'efit knots in psi ',ppknt
	ans=''
;	read,ans
	kppknt = n_elements(ppknt)
        if kppfnc gt 1 then kppcur= 2*kppknt
	nwtpre=n_elements(fwtprei)
	case nwtpre of
		0	: fwtpre=replicate(1.,nr)
		1	: fwtpre=replicate(fwtprei[0],nr)
		nr	: fwtpre=fwtprei
		else	: begin
				fwtpre=replicate(1.,nr)
				iwt=where(fwtprei[0:(nwtpre<nr)-1] ne 1.,nwt)
				if nwt ne 0 then fwtpre[iwt]=fwtprei[iwt]
			  end
	endcase
	if keyword_set(weight_der) and min(d[ix0:*],maxpre) lt -3e6 then begin
		hipre = where(d le -3e6 and rhopress ge x0[0],nhi)
		inside = hipre-1
		outside=hipre+1
		test = [inside,hipre,outside]
		test = test[where(test ge ix0 and test le nr-1,ntst)]
		hivals=test[uniq(test,sort(test))]
		print,'High Derivatives at ',tsec[i],': ',d[hivals]
		fwtpre[hivals]=2.
	endif
	svdt=svdtol
	if keyword_set(kedge) then if (PeEdge[i] gt 0.) then svdt=1.e-6
	in1 = { ivesel:3,qvfit:0.95,kcalpa:(kppfnc gt 1) ? 0:1,kcgama:(kfffnc gt 1) ? 0:1,	$
		wtves:2.,ndokin:1,kprfit:1,	$
		kppfnc:kppfnc,kppknt:kppknt,ppknt:ppknt,kppcur:kppcur,	$
		npress:nr,rpress:rpress,pressr:pressr,	$
		zpress:zpress,kbetapr:1,	$
		pptens:pptens,				$
		svdtol1:svdt,condin:condin,fwtpre:fwtpre}
; KEFIT-LOCAL SAFETY: original was mdsout:1,keqdsk:-1 (results written ONLY to the
; MDS+ tree named by mds_tree, default EFIT01). Here: never write to MDS+, and
; write ASCII g/a-eqdsk files to the run directory instead.
	in1=create_struct(in1,{mdsgreen:mdsgreen,mdsout:0,keqdsk:1,	$
				iout:0,itek:0})
	if kppfnc eq 7 then in1=create_struct(in1,{kpphord:kpphord})
	if keyword_set(kedge) then if (peEdge[i] gt 0.) then $
		in1=create_struct(in1,{kedgep:1,pedge:peEdge[i],	$
			pe_psin:ped_pos[i],pe_width:ped_width[i]})

	if keyword_set(fixbdr) and (zsep50 gt 0.239) then begin
		nbdry=1
       		rbdry=0.69
       		zbdry=zsep50
       		if n_elements(fwtbdry) eq 0 then fwtbdry=0.5
                if n_elements(sigrbd) eq 0 then sigrbd=0.0005
                if n_elements(sigzbd) eq 0 then sigzbd=0.0005
       		in1=create_struct(in1,{nbdry:nbdry,rbdry:rbdry,zbdry:zbdry,fwtbdry:fwtbdry})
      		in1=create_struct(in1,{sigrbd:sigrbd,sigzbd:sigzbd,kinput:-1})
	endif
	if keyword_set(errorq) then $
		in1=create_struct(in1,{errorq:errorq})
	if keyword_set(sigpr) then begin
		case ((n_elements(sigpr))<nr) of
			1 	: sigpre=sigpress_ts
			2 	: if (sigpr[0] lt 0.) then sigpre=sigpr else $
						message,/info,'Error in SIGPR; using defaults'
			nr	: sigpre=sigpr[0:nr-1]
			else	: message,/info,'Wrong number of values in SIGPR; using defaults'
		endcase
		if n_elements(minsig) ne 0 then sigpre=sigpre>minsig
                if ~array_equal(finite(sigpre),1b) and keyword_set(debug) then stop,'Error in sigpre'
		in1=create_struct(in1,{sigpre:sigpre})
	endif
;
	if n_elements(newtree) ne 0 then 		$
		in1=create_struct(in1,{mds_tree:newtree})
	if n_elements(efit_root) ne 0 then in1=create_struct(in1,{efit_root:efit_root})
	if n_elements(efit_shot) ne 0 then in1=create_struct(in1,{efit_shot:efit_shot})

; Use fspline as well:
	if keyword_set(fspline) then begin
		kfffnc=6
		if n_elements(fftens) eq 0 then fftens = tension
		if n_elements(ffknti) eq 0 then ffknt=ppknt else ffknt=ffknti
		kffknt= n_elements(ffknt)
		kffcur=2*kffknt
		inf={kfffnc:kfffnc,kffknt:kffknt,ffknt:ffknt,fftens:fftens,kffcur:kffcur}
	endif
	if keyword_set(johm) then begin
		if n_elements(kfffnc) eq 0 then kfffnc=6
		case kfffnc of
			0 : begin
				kffknt=0
				ffknt=0.
				fftens=1.
			     end
			6 : begin
				if n_elements(fftens) eq 0 then fftens = tension
				ffknt0=ppknt0
				if keyword_set(kedge) and (kzeroj gt 0) then ffkntx=[0,sizeroj[0],1.] 
				ffknt_e=ppknt_e
				if n_elements(ffknti) eq 0 then begin
					ffknt=[ffknt0,ffknt_e] 
					if keyword_set(kedge) then if (peEdge[i] gt 0.) then ffknt=ffkntx
				endif else ffknt=ffknti
				ffknt = ffknt[uniq(ffknt,sort(ffknt))]		
				kffknt= n_elements(ffknt)
				kffcur=2*kffknt
				end
			7 : begin
				if n_elements(kffhord) eq 0 then kffhord=11
				if n_elements(kffcur) eq 0 then kffcur=4
				kffknt=0
				ffknt=0.
				fftens=1.
			    end
			else : begin
				kffknt=0
				ffknt=0.
				fftens=1.
			       end
		endcase
;
		if keyword_set(neo) then begin
			nustare=nustar(den,te,eps,qval)
			nustari=nustar(den,te*(factor-1.),eps,qval,/ion)
			sauter,ftk,nustare,nustari,f33=f33,l31=l31,l32=l32,l34=l34,alpha=alpha
			sigmaj=sigma_sp*f33
		endif else sigmaj=sigma_sp
		vzeroj = ephi*sigmaj[ix1:*]/jnorm *johm

		if keyword_set(jboot) then begin	; Seems to be a sign problem here?
			dpdpsi=deriv(rhopress,presse*factor)/sidif/presse/factor
			dtedpsi=deriv(rhopress,te)/sidif/te
			dtidpsi=deriv(rhopress,te*(factor-1.))/sidif/te/(factor-1.)
			bootcur=(bzero[itefit]/b2)*fpolj*presse	$
				*(l31*factor*dpdpsi + l32*dtedpsi + l34*alpha*dtidpsi)
			vzeroj = vzeroj+bootcur[ix1:*]/jnorm
		endif

		if n_elements(rzeroj) eq 0 then $
			rzeroj = fltarr(kzeroj)	$	
			else if n_elements(rzeroj) ne kzeroj then rzeroj=replicate(rzeroj[0],kzeroj)

; 
		inf={kfffnc:kfffnc,kffknt:kffknt,ffknt:ffknt,	$
			fftens:fftens,kffcur:kffcur,		$
			kzeroj:kzeroj,rzeroj:rzeroj}
		if keyword_set(kedge) then if (peEdge[i] gt 0.) then $
			inf=create_struct(inf,{kedgef:1,fe_psin:ped_pos[i],fe_width:ped_width[i]})
		if kfffnc eq 7 then inf=create_struct(inf,{kffhord:kffhord})
		inwant={sizeroj:sizeroj,vzeroj:vzeroj,fwtxxj:fwtxxj}
	endif
; Add sawtooth constraint entries to namelists
        if keyword_set(sawtooth) then begin
           in1_tags = tag_names(in1)
           if n_elements(inwant) ne 0 then inw_tags = tag_names(inwant)
           if siwant[i] gt 0. then begin
              if array_equal(in1_tags eq "FWTQA",0b) then in1 = create_struct(in1,{fwtqa:fwtqa}) else in1.fwtqa=fwtqa
              if array_equal(in1_tags eq "ERRORQ",0b) then in1 = create_struct(in1,{errorq:errorq}) else in1.errorq=errorq
              inwant_saw = {fwtxxq:fwtxxq,fqsiw:fqsiw,nqwant:nqwant,jwantm:jwantm,siwantq:siwant[i] }
            endif else begin
               if array_equal(in1_tags eq "FWTQA",0b) then in1=create_struct(in1,{fwtqa:fwtqa_NoSaw}) else in1.fwtqa=fwtqa_NoSaw
               if array_equal(in1_tags eq "ERRORQ",0b) then in1=create_struct(in1,{errorq:errorq_NoSaw}) else in1.errorq=errorq_NoSaw
                inwant_saw = {fwtxxq:0.,nqwant:nqwant_NoSaw}
            endelse
            inws_tags = tag_names(inwant_saw)
            if ~n_elements(inwant) || array_equal(tag_names(inwant),tag_names(inwant_saw)) then inwant=temporary(inwant_saw) $
            else for itag=0,n_tags(inwant_saw)-1 do begin
               this_tag = where(inw_tags eq inws_tags[itag],count)
               if count eq 0 then inwant=create_struct(inwant,inws_tags[itag],inwant_saw.(itag)) else inwant.(this_tag) = inwant_saw.(itag)
            endfor
         endif
        if n_elements(inf) eq 0 and (kfffnc eq 0) and n_elements(kffcur) ne 0 then begin
           inf = {kfffnc:kfffnc,kffcur:kffcur}
        endif
	if n_elements(inf) ne 0 then in1=create_struct(in1,inf)
	if n_elements(in1v) ne 0 then in1=create_struct(in1,in1v)
	if n_elements(inwantv) ne 0 then 	$
		case n_elements(inwant) of
		0 : inwant=inwantv
		else: inwant=create_struct(inwant,inwantv)
		endcase
;  Create an EDAT structure, which could be incorporated into the kfile
;  to preserve the input data for future reference. EFIT will not try
;  to read this namelist from this file at present. 
	edat =	{npneth:nr,dnethom:den,sgneth:sigd_tst[*,i],rneth:rpresst[0:nr-1,i],zneth:zpress,	$
		 npteth:nr,tethom:te,sgteth:sigt_tst[*,i],rteth:rpresst[0:nr-1,i],zteth:zpress,	$
		 npress:nr,rpress:rpress,zpress:zpress,pressr:pressr,sigpre:sigpre,		$
		 nption:nr,tionex:te*(factor-1.),sigti:sigt_tst[*,i]*(factor-1.),rion:rpresst[0:nr-1,i],zion:zpress}
;
	edit_kfile,shot,tmsec,key='k',newkey=newkey,in1=in1,inwant=inwant,templines=templines,edat=edat

endfor

endif

; KEFIT-LOCAL SAFETY: the original /RUNEFIT block below (now fully commented out,
; prefix ";KEFIT-NOWRITE;") created an MDS+ pulse (mdstcl create pulse), ran EFIT
; mode 2 writing into the tree (spawn_efitk mode=2), and mdsput the command line
; into \TOP:COMMENTS. Mode-2 EFIT is run separately from kEFIT, on k-files that
; have been checked for mdsout=0.
if keyword_set(runefit) then message,'KEFIT-LOCAL: /RUNEFIT is disabled (would write to MDS+).'
;KEFIT-NOWRITE; if 0 then begin   ; KEFIT-LOCAL: original block kept for reference, never executed
;KEFIT-NOWRITE; 	treestr=newtree+'_'+strtrim(string(efit_shot),2)
;KEFIT-NOWRITE; 	mdsopen,newtree,efit_shot,/q,stat=open_stat
;KEFIT-NOWRITE; 	if not (open_stat and 1) then begin
;KEFIT-NOWRITE; 		message,/info,'Target tree '+treestr+' does not exist.'
;KEFIT-NOWRITE; 		message,/info,'Creating new pulse file'
;KEFIT-NOWRITE; 		mdstcl,'set verify'
;KEFIT-NOWRITE; 		mdstcl,'set tree '+newtree
;KEFIT-NOWRITE; 		mdstcl,'create pulse '+string(efit_shot)
;KEFIT-NOWRITE; 		mdstcl,'close'
;KEFIT-NOWRITE; 		mdstcl,'set noverify'
;KEFIT-NOWRITE; 	endif else begin
;KEFIT-NOWRITE; 		uid=mdsvalue('\top:userid',/q,stat=ustat)
;KEFIT-NOWRITE; 		if (ustat and 1) then begin
;KEFIT-NOWRITE; 			date=mdsvalue('\efit_aeqdsk:uday',/q,stat=dstat)
;KEFIT-NOWRITE; 			if (dstat and 1) then begin
;KEFIT-NOWRITE; 				message,/info,treestr+' contains data stored by '+uid[0]+' on '+date
;KEFIT-NOWRITE; 				message,/info,'If you do not mean to overwrite this tree, ^C out in the next three seconds'
;KEFIT-NOWRITE; 				wait,3
;KEFIT-NOWRITE; 			endif
;KEFIT-NOWRITE; 		endif
;KEFIT-NOWRITE; 		mdsclose,newtree,efit_shot
;KEFIT-NOWRITE; 	endelse
;KEFIT-NOWRITE; 	if (os eq 'vms') then stime=!stime else stime=systime(1)
;KEFIT-NOWRITE; 	spawn_efitk,shot,time,mode=2,key=newkey,exe=exe,dir=dir
;KEFIT-NOWRITE; ; Open the tree, check if new data is present, and if so write the command line to 
;KEFIT-NOWRITE; ; \TOP:COMMENTS
;KEFIT-NOWRITE; 	mdsopen,newtree,efit_shot,/q,stat=stat
;KEFIT-NOWRITE; 	if (stat and 1) then begin
;KEFIT-NOWRITE; 		case os of
;KEFIT-NOWRITE; 		'vms' : if (mdsvalue('seconds_since(getnci(\efit_kfiles,"TIME"),$)',stime) gt 0.) then $
;KEFIT-NOWRITE; 			mdsput,'\top:comments','$',(recall_commands())[0]
;KEFIT-NOWRITE; 		else  : if ((mdsvalue('cvttime(getnci(\efit_kfiles,"TIME"))')-stime) gt 0) then $
;KEFIT-NOWRITE; 			mdsput,'\top:comments','$',(recall_commands())[0]
;KEFIT-NOWRITE; 		endcase
;KEFIT-NOWRITE; 	endif
;KEFIT-NOWRITE; endif
if keyword_set(debug) then stop,'Check it out'
return
end

