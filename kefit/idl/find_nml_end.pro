function find_nml_end, lines
;+
; KEFIT-LOCAL rewrite of /mnt/home/wolfe/idl/run_efit/find_nml_end.pro
;
; Usage: result = find_nml_end(lines)
; Returns the index of the line holding the end of a Fortran namelist, i.e. the
; first "/" or "$END" (or "&END") that is NOT inside a quoted string. Returns -1
; if there is none.
;
; Why rewritten: the original only treated single quotes (') as string
; delimiters. The k-files written by the current EFIT (mode -5) use F90 namelists
; with DOUBLE-quoted strings, e.g.
;     TABLE_DIR="/usr/local/cmod/codes/efit/green/      ",
; so the original returned that line, and edit_kfile inserted all kinetic
; settings INSIDE the TABLE_DIR string. EFIT would then have ignored them and
; used the inherited MDSOUT=1 / MDS_TREE='efit21' (i.e. written to EFIT21).
;
; Here every character is scanned in order, across lines, keeping track of
; whether we are inside a '...' or "..." string. A doubled quote inside a
; string ('' or "") toggles the state twice, so it is handled correctly.
;-
quote = ''                         ; '' = not in a string, else the open quote char
for iline = 0L, n_elements(lines) - 1 do begin
   line = lines[iline]
   n = strlen(line)
   for ic = 0L, n - 1 do begin
      c = strmid(line, ic, 1)
      if quote ne '' then begin              ; inside a string: look only for its end
         if c eq quote then quote = ''
         continue
      endif
      if (c eq "'") or (c eq '"') then begin ; start of a string
         quote = c
         continue
      endif
      if c eq '!' then break                 ; F90 comment: rest of line ignored
      if c eq '/' then return, iline         ; unquoted slash ends the namelist
      if (c eq '$') or (c eq '&') then begin
         if strupcase(strmid(line, ic, 4)) eq strupcase(c + 'END') then return, iline
      endif
   endfor
endfor
return, -1
end
