; KEFIT-LOCAL: include removed (compiled by setup_kefit.pro): @/home/wolfe/vms-idl/idl/cmod/efit/filhd.pro
; KEFIT-LOCAL: include removed (compiled by setup_kefit.pro): @/home/wolfe/idl/edit_arr.pro
; KEFIT-LOCAL: include removed (compiled by setup_kefit.pro): @/home/wolfe/vms-idl/idl/cmod/efit/struct2nml.pro
; KEFIT-LOCAL: include removed (compiled by setup_kefit.pro): @/home/wolfe/idl/run_efit/find_nml_end.pro
pro edit_kfile,shotno,times,key=key,newkey=newkey,rpress=rpress,pressr=pressr,$
	in1=in1,inwant=inwant,templines=templines,debug=debug,ins=ins,edat=edat
;+
; Routine to modify an existing EFIT input file (Kfile). 
; The original version of this file was part of DO_EFIT_TANH.PRO
; which took input keywords RPRESS and PRESSR. 
; This revised version retains those inputs for backward compatibility
; , but makes a more general editor by using the structure input keywords
; IN1 and INWANT, which can be used to change any input variable in 
; those namelists
;
; Arguments:
;	SHOTNO	-> LON	C-Mod shot number for specifying kfile
;	TIMES	-> 	Times in msec for specifying kfile
; Keywords:
;	Key	-> STR	Prefix of input Kfile; defaults to "K"
;	Newkey	-> STR	Prefix of output kfile; defaults to "Q"
;	IN1	-> Struc Anonymous structure containing variables and values to be 
;			 inserted in the IN1 namelist. 
;	INWANT	-> Struc Anonymous structure containing variables and values to be 
;			 inserted in the INWANT namelist. 
;	INS	-> Struc Anonymous structure containing variables and values to be
;			inserted in the INS namelist
;	EDAT	-> Struc Anonymous structure containing variables and values to be
;			inserted in the EDAT namelist (not presently read from the
;			kfile by EFIT)
; Procedure:
;	The input file is read in, the ends of each namelist located,
;	and lines specifying the new values for each variable inserted
;	before the $END line.
; Revisions:
;	980520	Created, based on routine of the same name in DO_EFIT_TANH.PRO
;	000109	Fixed format for string elements to use H format for 's
;	000808	Add TEMPLINES keyword
;	009006	Add INS keyword
;	010307	Add code to recognize F90 style namelists
;	010314	Added EDAT namelist, via call to new STRUCT2NML routine
;	020315	Changed @ lines to Un*x syntax
;       080416  Changed @ lines to point to local Linux disks
;     20100929  Keep track of input lines echoed to output and flush remaining
;               lines at end of routine
;-
if n_elements(key) eq 0 then key='k'
if n_elements(newkey) eq 0 then newkey='q'
;if shotno le 999999 then forshot='(i6.6,".",i5.5)' else forshot='(i9.9,".",i5.5)'
for i=0,n_elements(times)-1 do begin
	filhd=filhd(shotno,times[i])
	infile = key+filhd
;
	inlines = read_arr(infile,err,max_lines=1000)
; KEFIT-LOCAL SAFETY: the base k-file (EFIT mode -5) inherits MDSOUT=1 from the
; source tree's EFITIN namelist (e.g. EFIT21), which would make a mode-2 run write
; its results into that tree. Force every MDSOUT assignment to 0 here, so the
; output k-file never contains MDSOUT=1 anywhere (run_efitkts also appends MDSOUT=0).
	for iline=0L,n_elements(inlines)-1 do begin
		if stregex(inlines[iline],'^[ ]*MDSOUT[ ]*=',/boolean,/fold_case) then begin
			message,/info,'KEFIT-LOCAL: '+infile+': "'+strtrim(inlines[iline],2)+'" -> MDSOUT= 0'
			inlines[iline] = ' MDSOUT=          0,'
		endif
	endfor
	if (n_elements(IN1) ne 0) or (n_elements(PRESSR) ne 0) or (n_elements(TEMPLINES) ne 0) then begin
		ip_in1 = where((strpos(inlines,"$IN1") ge 0) or (strpos(inlines,"&IN1") ge 0), nin1)
		if nin1 eq 0 then message,' Error - No IN1 namelist found in '+infile
		iend1 = find_nml_end(inlines[ip_in1[0]:*])
		if iend1 gt 0 then begin
			iend1=iend1+ip_in1[0]
			nend=1
		endif else nend=0
;		iend1 = (where((strpos(inlines[ip_in1[0]:*],"$END") ge 0) or $
;				(strpos(inlines[ip_in1[0]:*],"/") ge 0),nend))[0] + ip_in1[0]
; The problem with the above logic, especially on Un*x, is
; that "/" can appear in a quoted string value. I need to 
; parse the line more carefully. 
		if nend ne 0 then ipoint=iend1-1 else message,' Error - NO $END statement in '+infile
		outlines = inlines(0:ipoint)
; The other problem is that the "/" or "$END" can be preceded 
; by namelist data that we may want to change. 
                ilast=rstrpos(inlines[iend1],"/")>rstrpos(inlines[iend1],"$END") ;find NML terminator
                blast=strmid(inlines[iend1],0,ilast) 				; anything in front?
                if strlen(strtrim(blast,2)) gt 0 then begin			; if not just whitespace then
                    outlines=[outlines,blast]					; copy it to outlines
                    blank=string(' ',form='(a'+strtrim(string(ilast))+')') 	; and replace it with blanks
                    inlines[iend1]=blank+strmid(inlines[iend1],ilast)		; in the inlines
                endif 
		if n_elements(templines) ne 0 then outlines=[outlines,templines]
		npress = n_elements(pressr)
		if npress ne 0 then begin 
			datline0 = string('  NPRESS= ',npress)
			datline1 = string('  PRESSR= ',pressr,form='(a,(5g))')
			datline2 = string('  RPRESS= ',rpress,form='(a,(5g))')
;			datline3 = string('  ZPRESS= ',replicate(zpress(i),npress),form='(a,(5g))')
			datline3 = ''
			outlines = [outlines,datline0,datline1,datline2,datline3,inlines(ipoint+1:*)]
		endif else if (n_elements(in1) ne 0) then begin
			tags=tag_names(in1)
			for itag=0,n_tags(in1)-1 do begin
				ss = size(in1.(itag))
				type = ss[ss[0]+1]
				case type of
					2 : form= "(3x,a,'= ',(5i))"
					3 : form= "(3x,a,'= ',(5i))"
					4 : form= "(3x,a,'= ',(5g))"
					5 : form= "(3x,a,'= ',(5g))"
					7 : form= "(3x,a,'= ',(5(1h',a,2h' ,:)))"
					else : form=''
				endcase
				outlines=[outlines,string(tags[itag],in1.(itag),form=form)]
			endfor
			outlines = [outlines,inlines[iend1]]
                        ipoint = iend1
		endif
	endif
	swant = size(inwant)
	if swant[swant[0]+1] eq 8 then begin
		nwant = n_tags(inwant)
		ip_inwant = (where((strpos(inlines[iend1:*],"$INWANT") ge 0) or $
				   (strpos(inlines[iend1:*],"&INWANT") ge 0),niw))[0]+iend1
		if niw eq 0 then outlines=[outlines,' $INWANT'] else begin
			iendw = find_nml_end(inlines[ip_inwant:*])
			if (iendw gt 0) then begin
				iendw=iendw+ip_inwant
				nendw=1
			endif else nendw=0
;			iendw = (where((strpos(inlines[ip_inwant:*],"$END") ge 0) or $
;				       (strpos(inlines[ip_inwant:*],"/") ge 0),nendw))[0]+ip_inwant
			if nendw ne 0 then ipoint=iendw-1 else message,'Error -- INWANT has no "$END".'
			outlines = [outlines,inlines[ip_inwant:ipoint]]
		endelse
		tags=tag_names(inwant)
		for itag=0,nwant-1 do begin
			ss = size(inwant.(itag))
			type = ss[ss[0]+1]
			case type of
				2 : form= "(3x,a,'= ',(5i))"
				3 : form= "(3x,a,'= ',(5i))"
				4 : form= "(3x,a,'= ',(5g))"
				5 : form= "(3x,a,'= ',(5g))"
				7 : form= "(3x,a,'= ',(5(',a,')))"
				else : form=''
			endcase
			outlines=[outlines,string(tags[itag],inwant.(itag),form=form)]
		endfor
		if niw ne 0 then begin
                    outlines=[outlines,inlines[iendw]] 
                    ipoint = iendw
                    endif else outlines=[outlines,' $END']
	endif else begin
		outlines = [outlines,inlines[iend1+1:*]] ; this line is probably still broken 1100929
                ipoint = n_elements(inlines)-1
	endelse
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;	
;  There is actually a logical error in the preceding ELSE clause	;
;  in the event that INWANT is not present, but one of the other 	;
;  namelists (presently INS or EDAT) is. In that case, outlines will	;
;  already have been written to include the original namelists, and 	;
;  probably a HEADER line (at the end) which will cause the resulting	;
;  file to be invalid. 							;
;									;
;  Furthermore, if I simply move the ELSE section to the end, it may do	;
;  the wrong thing? I need to think about this. For the moment, it is	;
;  all academic, since the KFILE written by EFIT mode 5 doesn't contain	;
;  INS and certainly never contains EDAT. However, the INS nml may show	;
;  up soon, if the MSE starts working. - smw 3/14/2001			;
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
	sins = size(ins)
	if sins[sins[0]+1] eq 8 then begin
		nins = n_tags(ins)
		ip_ins = (where((strpos(inlines[iend1:*],"$INS") ge 0) or $
				(strpos(inlines[iend1:*],"&INS") ge 0),nis))[0]+iend1
		if nis eq 0 then outlines=[outlines,' $INS'] else begin
			iends = find_nml_end(inlines[ip_ins:*])
			if iends gt 0 then begin
				iends=iends+ip_ins
				nends=1
			endif else nends=0
;			iends = (where((strpos(inlines[ip_ins:*],"$END") ge 0) or $
;				       (strpos(inlines[ip_ins:*],"/") ge 0),nends))[0]+ip_ins
			if nends ne 0 then ipoint=iends-1 else message,'Error -- INS has no "$END".'
			outlines = [outlines,inlines[ip_ins:ipoint]]
		endelse
		tags=tag_names(ins)
		for itag=0,nins-1 do begin
			ss = size(ins.(itag))
			type = ss[ss[0]+1]
			case type of
				2 : form= "(3x,a,'= ',(5i))"
				3 : form= "(3x,a,'= ',(5i))"
				4 : form= "(3x,a,'= ',(5g))"
				5 : form= "(3x,a,'= ',(5g))"
				7 : form= "(3x,a,'= ',(5(',a,')))"
				else : form=''
			endcase
			outlines=[outlines,string(tags[itag],ins.(itag),form=form)]
		endfor
		if nis ne 0 then begin
                    outlines=[outlines,inlines[iends]] 
                    ipoint = iends
                endif else outlines=[outlines,' $END']
	endif
	if n_elements(edat) ne 0 then begin
		struct2nml,'EDAT',edat,outlines,inlines,IPOINT=ipoint_edat
                if n_elements(ipoint_edat) ne 0 then ipoint=ipoint_edat>ipoint
        endif
        if ipoint lt (n_elements(inlines)-1) then outlines = [outlines,inlines[ipoint+1:*]]
	outfile = newkey+filhd
	write_arr,outlines,outfile,err
endfor
if keyword_set(debug) then stop,' Check it out.'
return
end



