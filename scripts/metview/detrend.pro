FUNCTION DeTrend, t, data, nan, TREND=trend, ORDER=order

IF N_ELEMENTS(nan) EQ 0 THEN nan = !VALUES.F_NAN
IF N_ELEMENTS(order) EQ 0 THEN order = 3

;* Save input *;
SAVE, FILENAME='detrend.tmp.sav', t, data, nan

;* 2010 Mar, detrend using cubic polynomials

  ;data = data[t,x] or data[t,x,y]
;   sz0 = SIZE(data)
;   nt = sz0[1]
;   nx = sz0[2]

  L1D = 0
  LND = 0
  sz = SIZE(data)
  nt = sz[1]
  CASE (1) OF
    sz[0] EQ 0: MESSAGE, 'NULL INPUT'
    sz[0] EQ 1: BEGIN
                  L1D = 1
                  data0 = FLTARR(nt,2)+nan
                  data0[*,0] = data
                  data = TEMPORARY(data0)
                  m = 2
                END
    sz[0] GE 2: BEGIN
                  LND = 1
                  m = PRODUCT(sz[2:sz[0]])
                  data = REFORM(data,nt,m)
                END
  ENDCASE

  ret   = FLTARR(SIZE(data,/DIM))+nan
  trend = FLTARR(SIZE(data,/DIM))+nan

  FOR j=0L,m-1L DO BEGIN
    dataj = REFORM(data[*,j])
    igood = WHERE(dataj NE nan AND ~FINITE(dataj,/NAN),cgood)
    IF cgood GT 0 THEN BEGIN
      tj = t[igood]
      dataj = (TEMPORARY(dataj))[igood]
      ;* to avoid large errors, remove the mean first *;
      t0 = MEAN(t)
      tj = tj - t0
      c0 = MEAN(dataj)
      dataj = dataj - c0
      coeff = POLY_FIT(tj,dataj,order,YFIT=yfit,STATUS=status)
      IF status EQ 3 THEN MESSAGE, 'NAN inputs encoutner'
      IF status EQ 2 THEN BEGIN
        PRINT, '% POLY_FIT: Warning: Invert detected a small pivot element.'
        PRINT, TRANSPOSE([[jd2year(t)],[REFORM(data[*,j])]])
        STOP
      ENDIF
      IF status EQ 1 THEN BEGIN
        PRINT, '% POLY_FIT: Singular matrix detected.'
        PRINT, TRANSPOSE([[jd2year(t)],[REFORM(data[*,j])]])
        STOP
      ENDIF
      ret[igood,j] = dataj-yfit
      trend[igood,j] = yfit+c0
    ENDIF
  ENDFOR
  IF L1D THEN BEGIN
    data = REFORM(data[*,0])
    ret = REFORM(ret[*,0])
    trend = REFORM(trend[*,0])
  ENDIF
  IF LND THEN BEGIN
    data = REFORM(data,[nt,sz[2:sz[0]]])
    ret = REFORM(ret,[nt,sz[2:sz[0]]])
    trend = REFORM(trend,[nt,sz[2:sz[0]]])
  ENDIF

;* restore input *;
RESTORE, FILENAME='detrend.tmp.sav'
SPAWN, 'rm -f detrend.tmp.sav'

RETURN, ret
END
