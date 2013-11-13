FUNCTION MnAve, t, y, nan, $
                JULIAN=julian,$
                WEIGHT=weight,$
                DOUBLE=double, $
                STDEV=y_mn_stdev,$
                FILL=fill

  IF N_ELEMENTS(nan) EQ 0 THEN nan=!VALUES.F_NAN
  IF N_ELEMENTS(weight) EQ 0 THEN weight=FLTARR(SIZE(y,/DIM))+1.D

  SAVE, FILENAME='mnave.tmp.sav', t, y, nan, weight

  L1D=0  &  LND=0
  sz = SIZE(y)
  nt = sz[1]
  CASE (1) OF
    sz[0] EQ 0: MESSAGE, 'NULL INPUT'
    sz[0] EQ 1: BEGIN
                  L1D = 1
                  y0 = DBLARR(nt,2)+nan
                  y0[*,0] = DOUBLE(y)
                  y = TEMPORARY(y0)
                  weight0 = DBLARR(nt,2)
                  weight0[*,0] = DOUBLE(weight)
                  weight = TEMPORARY(weight0)
                  m = 2
                END
    sz[0] GE 2: BEGIN
                  LND = 1
                  m = PRODUCT(sz[2:sz[0]])
                  y = REFORM(TEMPORARY(y),nt,m)
                  weight = REFORM(TEMPORARY(weight),nt,m)
                END
  ENDCASE

  IF KEYWORD_SET(JULIAN) THEN BEGIN
    IF MAX(t) LE JULDAY(1,1,1) THEN $
      MESSAGE, 'INPUT TIME BEING NOT JULIAN'
    CALDAT, t, mn, dy, yr
  ENDIF ELSE BEGIN
    IF MAX(t) GE JULDAY(1,1,1) THEN $
      MESSAGE, 'INPUT TIME BEING NOT DECIMAL YEAR'
    yr = FIX(t)
    dy = 365.*(t-FLOAT(yr))
    CALDAT, dy, mn
  ENDELSE

  y_mn = FLTARR(12,m)+nan
  y_mn_stdev = FLTARR(12,m)+nan
  FOR j=0,11 DO BEGIN
    ind = WHERE(mn EQ j+1,count)
    IF count GT 0 THEN BEGIN
      dummy = NanCenter(y[ind,*],nan,DIM=1,MEAN=ymean,$
                        WEIGHT=weight[ind,*],$
                        STDEV=ystdev)
      y_mn[j,*]=ymean
      y_mn_stdev[j,*]=ystdev
    ENDIF
  ENDFOR
  ;* Fill missing months with sinusoidal functions *;
  IF KEYWORD_SET(FILL) THEN BEGIN
    MESSAGE, 'FILL NOT DEVELOPED'
  ENDIF

  IF L1D THEN BEGIN
    y_mn = REFORM(y_mn[*,0])
    y_mn_stdev = REFORM(y_mn_stdev[*,0])
  ENDIF
  IF LND THEN BEGIN
    y_mn = REFORM(TEMPORARY(y_mn),[12,sz[2:sz[0]]])
    y_mn_stdev = REFORM(TEMPORARY(y_mn_stdev),[12,sz[2:sz[0]]])
  ENDIF

  IF NOT KEYWORD_SET(DOUBLE) THEN BEGIN
    y_mn = FLOAT(TEMPORARY(y_mn))
    y_mn_stdev = FLOAT(TEMPORARY(y_mn_stdev))
  ENDIF

  RESTORE, FILENAME='mnave.tmp.sav'
  FILE_DELETE, 'mnave.tmp.sav'

RETURN, y_mn
END

