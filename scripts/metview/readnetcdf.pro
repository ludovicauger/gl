;--------------------------------------------------------------------
;Function: ReadNetCDF
;--------------------------------------------------------------------
;Description:   Read data from a NetCDF file.  Users can either
;               retreive all or select some of the data from the
;               NetCDF file.  The retrieved data is output in a
;               structure, with tags identical to the names of
;               the variables in the NetCDF file. 
;Algorithms:    1. Open the NetCDF file
;               2. Loop over the variable IDs
;                   a. Get the data and the names of the variables
;                   b. Create the structure that will output to
;                      the user
;               3. Close the NetCDF file
;Arguments:     fname - the name of the NetCDF file
;               KEYWORDS:
;                 VAR_LIST - The name of the variables to be retreived
;                     If not supplied, all variables will be retreived
;                 INFO - If set, the headers of the NetCDF file
;                     will be printed on screen using *ncdump -h*
;Returns:       ncdata - A structure of data retrieved from the NetCDF 
;                        file. The tags are the same as the variables 
;                        have in the NetCDF file.
;               KEYWORDS:
;                 status - 1 if everything is fine, and 0 otherwise
;                          (under construction)
;Inputs:        A NetCDF file
;Outputs:       None
;Limitations:   (Not known)
;COMMON Blocks: None
;Known Errors:  (Not known)
;Modification History:
;    Feb 23, 2007 - Created by King-Fai Li, Caltech ESE

FUNCTION ReadNetCDF, fname, INFO = info, $
                            VAR_LIST = var_list, $
                            TAG_NAME = tag_name, $
                            STATUS = status, $
                            GLBATT = glbatt, $
                            ATTRIBUTES = ncatt, $
                            _EXTRA = _extra

;* The name of this program *;
progname = "ReadNetCDF"

;* Open The NetCDF file *;
ncid = NCDF_OPEN(fname)        

;* Print the headers of the NetCDF file if required *;
IF KEYWORD_SET(INFO) THEN BEGIN
  PRINT, "  ##################   NetCDF FILE INFO   ####################"
  SPAWN, "ncdump -h " + fname
  PRINT, "  ################   END NetCDF FILE INFO   ###################"
ENDIF


;* Inquire the number of dimensions, variables and global *;
;* attributes in an output structure.  The last output    *;
;* number is the position of an infinite dimension array. *;
;* NCDF_INQUIRE => {NDIMS: 0L, NVARS: 0L, NGATTS: 0L, RECDIM: 0L}
fileinfo = NCDF_INQUIRE(ncid)

;* Get global attribute *;
IF fileinfo.NGATTS GT 0 THEN BEGIN
  glbname = STRARR(fileinfo.NGATTS)
  glbatt = STRARR(fileinfo.NGATTS)
  FOR i=0,fileinfo.NGATTS-1 DO BEGIN
    glbatt0 = ''
    glbname[i] = NCDF_ATTNAME(ncid, /GLOBAL, i)
    NCDF_ATTGET,ncid,/GLOBAL,glbname[i],glbatt0
    glbatt[i] = glbname[i]+':'+STRING(BYTE(glbatt0))
  ENDFOR
  IF fileinfo.NGATTS EQ 1 THEN BEGIN
    glbname = glbname[0]
    glbatt  = glbatt[0]
  ENDIF
ENDIF ELSE glbatt = ''

;* If VAR_LIST is not supplied, the default  *;
;* is to run  through over all the variables *;
;* NCDF_VARINQ =>                                                  *; 
;*   {NAME:"", DATATYPE:"", NDIMS:0L, NATTS:0L, DIM:LONARR(NDIMS)} *;
IF N_ELEMENTS(var_list) EQ 0 THEN BEGIN
  var_list = STRARR(fileinfo.NVARS)
  FOR j = 0, fileinfo.Nvars - 1 DO BEGIN
     var_list[j] = (NCDF_VARINQ(ncid, j)).NAME
  ENDFOR
ENDIF ELSE IF SIZE(var_list,/TYPE) EQ 2 THEN BEGIN
  var_list0 = STRARR(N_ELEMENTS(var_list))
  FOR j = 0, N_ELEMENTS(var_list)-1 DO BEGIN
     var_list0[j] = (NCDF_VARINQ(ncid,var_list[j])).NAME
  ENDFOR
  var_list = TEMPORARY(var_list0)
ENDIF

IF N_ELEMENTS(tag_name) EQ 0 THEN tag_name = var_list ELSE $
  IF N_ELEMENTS(tag_name) NE N_ELEMENTS(tag_name) THEN $
    MESSAGE, 'VAR_LIST AND TAG_NAME MUST HAVE SAME NUMBER OF ELEMENTS'

;* Record the number of variables to be retrieved *;
nvar_retrieve = N_ELEMENTS(var_list)

;* Retrieve data to a buffer structure *;
FOR j = 0, nvar_retrieve - 1 DO BEGIN
  varid = NCDF_VARID(ncid, var_list[j])
  Natts = (NCDF_VARINQ(ncid,varid)).Natts
  IF Natts GT 0 THEN BEGIN
    FOR k=0,Natts-1 DO BEGIN
      attname = NCDF_ATTNAME(ncid, varid, k)
      NCDF_ATTGET,ncid, varid, attname, value0
      ncattjk = N_ELEMENTS(value0) GT 1 ? $
                STRING(BYTE(value0)) : DOUBLE(value0)
      IF k EQ 0 THEN ncattj = CREATE_STRUCT(attname, ncattjk) $
      ELSE ncattj = CREATE_STRUCT(ncattj, attname, ncattjk)
    ENDFOR
  ENDIF ELSE ncattj='N/A'
  NCDF_VARGET, ncid,  varid, varvalue, _EXTRA=_extra
  IF STRUPCASE((NCDF_VARINQ(ncid,varid)).DataType) EQ 'CHAR' THEN BEGIN
    varvalue=STRING(BYTE(varvalue))
  ENDIF
  IF j EQ 0 THEN BEGIN
    ncdata = CREATE_STRUCT(tag_name[j], varvalue)
    ncatt = CREATE_STRUCT(tag_name[j], ncattj)
  ENDIF ELSE BEGIN
    ;* Be sure to avoid any repeated entries *;
    tag_list = TAG_NAMES(ncdata)
    tag_loc  = WHERE(tag_list EQ STRUPCASE(tag_name[j]), counttag)
    if counttag EQ 0 then tagname = tag_name[j] $
    else begin
      tagname = tag_name[j]+STRCOMPRESS(STRING(counttag,FORMAT='(I)'),/REM)
      PRINT, "  %% "+progname+": Repeated variable name "$
             +STRUPCASE(tag_name[j])
      PRINT, "  %% "+progname+": Moving "+tag_name[j]+" to "+tagname
    endelse
    FOR ii=0,9 DO BEGIN
      IF ii LE 9 THEN BEGIN
        IF STRMATCH(STRMID(tagname,0,1),'*'+STRING(ii,FORMAT='(I1)')+'*')$
        THEN tagname='a'+tagname
      ENDIF
    ENDFOR
    symbol=['.','-']  &  replace=['d','h']
    FOR ii=0,1 DO BEGIN
        WHILE 1 DO BEGIN
          spos = STRPOS(tagname,symbol[ii])
          IF spos[0] GT 0 THEN $
            STRPUT, tagname,replace[ii],spos $
          ELSE GOTO,done
        ENDWHILE
        done:
    ENDFOR
    ncdata = CREATE_STRUCT(ncdata, tagname, varvalue)
    ncatt = CREATE_STRUCT(ncatt, tagname, ncattj)
  ENDELSE
ENDFOR

;* Done. Close the NetCDF file. *;
NCDF_CLOSE, ncid

;* Everything is well done *;
status = 1

RETURN, ncdata
END
