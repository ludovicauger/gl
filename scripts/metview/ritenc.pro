PRO RiteNC, ncname, coord, data, GLOBAL=global, NOLOG=nolog

ncid = NCDF_CREATE(FILE_DIRNAME(ncname)+'/'$
                   +FILE_BASENAME(ncname,'.nc')+'.nc', /clobber)

ncoord = N_TAGS(coord)
coordtag = STRLOWCASE(TAG_NAMES(coord))
dimid = LONARR(ncoord)
coordid = LONARR(ncoord)
coorddim = LONARR(ncoord)

FOR i=0,ncoord-1 DO BEGIN
  nsubtag = N_TAGS(coord.(i))
  subtag  = STRLOWCASE(TAG_NAMES(coord.(i)))
  IF nsubtag NE 2 THEN $
    MESSAGE, 'Dimension variables must contain two and only two '+$
             ' tags "value" and "att"; "att" must contain at least'+$
             ' one tag "unit"'
  ia = WHERE(subtag EQ 'value',ca)
  IF ca EQ 0 THEN $
    MESSAGE, 'Attribute "value" is missing for '+coordtag[i]
  ia = WHERE(subtag EQ 'att',ca)
  IF ca EQ 0 THEN $
    MESSAGE, 'Attribute "att" is missing for '+coordtag[i]
  natt = N_TAGS(coord.(i).att)
  IF natt EQ 0 THEN $
    MESSAGE, coordtag[i]+' must have at least an atttribute "unit"'
  att  = STRLOWCASE(TAG_NAMES(coord.(i).att))
  coorddim[i] = N_ELEMENTS(coord.(i).value)
  type = SIZE(coord.(i).value,/TYPE)
  ia = WHERE(att EQ 'unlimited',ca)
  IF ca EQ 0 THEN dimid[i]=NCDF_DIMDEF(ncid,coordtag[i],coorddim[i]) $
    ELSE dimid[i]=NCDF_DIMDEF(ncid,coordtag[i],/UNLIMITED)
  coordid[i] = NCDF_VARDEF(ncid,coordtag[i],[dimid[i]],$
                    LONG=type EQ 2 OR type EQ 3, $
                    FLOAT=type EQ 4 OR type EQ 5)
  ia = WHERE(att EQ 'unit',ca)
  IF ca EQ 0 THEN $
    MESSAGE, 'Attribute "unit" is missing for '+coordtag[i]
  FOR j=0,natt-1 DO $
    NCDF_ATTPUT, ncid, coordid[i],att[j],coord.(i).att.(j)
ENDFOR

ndata = N_TAGS(data)
datatag = STRLOWCASE(TAG_NAMES(data))
dataid = LONARR(ndata)
LSTRDIM=0
FOR i=0,ndata-1 DO BEGIN
  nsubtag = N_TAGS(data.(i))
  subtag = STRLOWCASE(TAG_NAMES(data.(i)))
  IF nsubtag NE 3 THEN $
    MESSAGE, 'Data variables must contain three and only three '+$
             ' tags "value", "dim" and "att"; "att" must contain at least'+$
             ' one tag "unit"'
  ia = WHERE(subtag EQ 'value',ca)
  IF ca EQ 0 THEN $
    MESSAGE, 'Attribute "value" is missing for '+datatag[i]
  ia = WHERE(subtag EQ 'att',ca)
  IF ca EQ 0 THEN $
    MESSAGE, 'Attribute "att" is missing for '+datatag[i]
  ia = WHERE(subtag EQ 'dim',ca)
  IF ca EQ 0 THEN $
    MESSAGE, 'Attribute "dim" is missing for '+datatag[i]
  ndim = N_ELEMENTS(data.(i).dim)
  IF SIZE(data.(i).value,/N_DIM) NE ndim THEN $
    MESSAGE, 'NUMBER OF dim SPECIFICATION NOT MATCH WITH '+datatag[i]
  datasz = SIZE(data.(i).value,/DIM)
  dims  = INTARR(ndim)
  FOR j=0,ndim-1 DO BEGIN
    idim = WHERE(data.(i).dim[j] EQ coordtag,ctag)
    IF ctag EQ 0 THEN $
      MESSAGE, data.(i).dim[j]+' NOT FOUND FOR '+datatag[i]
    IF ctag GT 1 THEN $
      MESSAGE, 'MULTIPLE '+data.(i).dim[j]+' FOUND FOR '+datatag[i]
    IF datasz[j] NE coorddim[idim] THEN $
      MESSAGE, 'DATA '+datatag[i]+' DIM '+data.(i).dim[j]+$
               ' NOT MATCH WITH COORDINATES'
    dims[j]=dimid[idim]
  ENDFOR
  type = SIZE(data.(i).value,/TYPE)
  ischar = type EQ 7
  IF ischar THEN BEGIN
    IF ~LSTRDIM THEN BEGIN
      strid=NCDF_DIMDEF(ncid,'charlen',80)
      dimid=[dimid,strid]
      strcoord = NCDF_VARDEF(ncid,'charlen',[strid])
      coordid = [coordid,strcoord]
      NCDF_ATTPUT, ncid, strcoord,'name','Character Length'
      LSTRDIM=1
    ENDIF
    dims=REVERSE([dims,strid])
  ENDIF
  dataid[i] = NCDF_VARDEF(ncid,datatag[i],dims,$
                    LONG=type EQ 2 OR type EQ 3, $
                    FLOAT=type EQ 4 OR type EQ 5, $
                    CHAR=ischar)
  natt = N_TAGS(data.(i).att)
  IF natt EQ 0 THEN $
    MESSAGE, datatag[i]+' must have at least an atttribute "unit"'
  att  = STRLOWCASE(TAG_NAMES(data.(i).att))
  FOR j=0,natt-1 DO BEGIN
    NCDF_ATTPUT, ncid, dataid[i],att[j],data.(i).att.(j)
  ENDFOR
ENDFOR

;* Write Global Attributes *;
IF N_ELEMENTS(global) NE 0 THEN BEGIN
  ngbl = N_TAGS(global)
  IF ngbl EQ 0 THEN $
    MESSAGE, 'Global Attribute must be at least one tags'
  gbltag = STRUPCASE(TAG_NAMES(global))
  FOR i=0,ngbl-1 DO BEGIN
    IF SIZE(global.(i),/TYPE) NE 7 THEN $
      MESSAGE, 'GLOBAL ATTR ['+gbltag[i]+'] MUST BE A STRING'
    NCDF_ATTPUT, ncid, /GLOBAL, gbltag[i], global.(i)
  ENDFOR
ENDIF

NCDF_CONTROL, ncid, /ENDEF
FOR i=0,ncoord-1 DO BEGIN
  NCDF_VARPUT, ncid, coordid[i], coord.(i).value
ENDFOR
FOR i=0,ndata-1 DO BEGIN
  NCDF_VARPUT, ncid, dataid[i], data.(i).value
ENDFOR

NCDF_CLOSE, ncid

IF NOT KEYWORD_SET(NOLOG) THEN $
  PRINT, '  ## RITENC: '+ncname+' CREATED'

RETURN
END
