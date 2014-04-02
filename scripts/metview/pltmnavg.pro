PRO KillVar, x
IF N_ELEMENTS(x) GT 0 THEN y=TEMPORARY(x)
RETURN
END

PRO PltMNAVG, mnavg, lon, lat, $
            PLTNAME=pltname, NAN=nan, $
            MAXLVL=maxlvl,MINLVL=minlvl, $
;            CLEVELS=clevels,$
            WINDVEC=windvec,$
            CHARSIZE=charsize,$
            _EXTRA = _extra
;mnavg = [month, lon, lat]

  maplist=FILE_SEARCH('coastline_180W_540E*.dat',COUNT=nmap)
  IF nmap EQ 0 THEN MESSAGE, 'No Coastline Files ...'
  coast = LoadData(maplist[0])

  IF N_ELEMENTS(nan) EQ 0 THEN nan = !VALUES.F_NAN
  IF N_ELEMENTS(CHARSIZE) EQ 0 THEN charsize=1.

  ind = WHERE(mnavg NE nan, cvalid)
  IF cvalid GT 0 THEN BEGIN
    maxv = MAX(mnavg[ind],MIN=minv)
  ENDIF ELSE BEGIN
    maxv=1
    minv=-1
  ENDELSE
  IF N_ELEMENTS(maxlvl) EQ 1 THEN maxv=maxlvl
  IF N_ELEMENTS(minlvl) EQ 1 THEN minv=minlvl

;   IF N_ELEMENTS(clevels) EQ 0 THEN $
;     clevels= MAX(ABS([maxv,minv]))*$
;              [-1.,-0.7,-0.5,-0.3,-0.1,0.1,0.3,0.5,0.7,1.]

  IF N_ELEMENTS(pltname) NE 0 THEN SetPlot, pltname
  DEVICE, XOFFSET=0.5, /INCHES
  !P.MULTI=[0,2,9]
  !X.MARGIN=[1.5,0.1]
  !Y.MARGIN=[0.3,0.3]
  !Y.TICKLEN=1.2*!P.TICKLEN
  !X.TICKLEN=3.*!P.TICKLEN
  xtickint=!X.TICKINTERVAL  &  !X.TICKINTERVAL=60
  !P.CHARSIZE=2.3*charsize
  nplt = !P.MULTI[1]*!P.MULTI[2]
  pltpos = [nplt  ,nplt-2,nplt-4,nplt-6,nplt-8,nplt-10,$
            nplt-1,nplt-3,nplt-5,nplt-7,nplt-9,nplt-11]
  FOR pp=0,11 DO BEGIN
      IF NOT (pp EQ 5 OR pp EQ 11) THEN BEGIN
        xtickn = REPLICATE(' ',20)
        KillVar, xtickf
      ENDIF ELSE BEGIN
        xtickf = 'LongLab'
        KillVar, xtickn
      ENDELSE
      IF pp LE 5 THEN BEGIN
        ytickf = 'LatLab'
        KillVar, ytickn
      ENDIF ELSE BEGIN
        KillVar, ytickf
        ytickn = REPLICATE(' ',20)
      ENDELSE
      NOBAR = pp EQ 11 ? 0 : 1
      !P.MULTI[0]=pltpos[pp]
      PlotContour, REFORM(mnavg[pp,*,*]),lon,lat,  $
                   _EXTRA = _extra, NOBAR=nobar, $
                   YTICKN=ytickn, XTICKN=xtickn, $
                   XTICKF=xtickf,YTICKF=ytickf,  $
                   /BHORIZ,BPOS=[-8.9,1],BWIDTH=[1.9,2.5],$
;                   CLEVELS=clevels,$
                   MAXLVL=maxv, MINLVL=minv, $
                   BCHARSIZE=0.5*!P.CHARSIZE,$
                   BUNITPOS=[-3,1],$
                   NAN=nan
      OPLOT, coast[0,*], coast[1,*]
      IF N_ELEMENTS(windvec) GT 0 THEN BEGIN
        VELOVECT2, REFORM(windvec[0,pp,*,*]), $
                  REFORM(windvec[1,pp,*,*]), $
                  lon, lat, /OVERPLOT, NOCLIP=0, $
                  MISSING=ABS(nan)-(MACHAR()).eps,$
                  THICK=0.5*!P.THICK, /UNIFORM, $
                  LENGTH=1.2
      ENDIF
      LEGEND, BOX=0, PSPACING=0.,MARGIN=0.,SPACING=0.,$
              ['Month '+STRING(pp+1,FORMAT='(I2.2)')],$
              POSITION=[0.8,0.9],CHARSIZE=0.43*!P.CHARSIZE
  ENDFOR

  !X.TICKINTERVAL=xtickint
  IF N_ELEMENTS(pltname) NE 0 THEN SetPlot, /CLOSE

RETURN
END

