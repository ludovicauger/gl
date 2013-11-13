; -- Removing annual cycle --
; 
; Annual cycle is most dominant known periodicity in any data set. It is
; usually the anomaly over the annual cycle that is of interest. To study
; the anomaly, one must remove the annual cycle.
; 
; One might think that an annual cycle can be easily obtained by aligning
; all 365/366 days day-by-day for different years and then averaging.
; However, the annual cycle so obtained will still be contaminated by
; daily fluctuations, which is too noisy to be useful. So we usually do it
; in the following way.
; 
; Divide a year into 12 months. At each location, average the data
; month-by-month. Then do an interpolation to get the 365/366-day annual
; cycle, depending on whether the year is a leap year or not.
; 
; To overcome the leap year problem, you can define the time axis in
; fractional year instead of day number. Also when you do interpolation
; from 12 months to 365/366 days, you have to assume that the 12-month
; averages are centered at the middle of the month. For example, the
; 12-month cycle y0=[m1 m2 ... m12] corresponds to fractional years
; t0=[15/365 46/365 ... 350/365] (or [15/366 46/365 ... 350/366] for leap
; years).
; 
; At some point you will need to estimate the value on January 1st
; (1/365), ..., January 14th (14/365) or December 16th, ..., December 31st
; (365/365). If you use this 12-month cycle, the values at t=1/365 or
; 365/365 can only be extrapolated, which is not accurate. So, you will
; need to define a 14-month cycle with
; t1=[-15/365,15/365,...,350/365,380/365] such that the values between
; January 1st-14th and December 16th-31st can be estimated by
; interpolation. Of course, you will have to define a new
; array y1=[m12 m1 m2 ... m12 m1] as the 14-month cycle.
; 
; To interpolate, you can either *spline* or *interp1*. *spline*
; interpolates the missing data with a cubic polynomial. *interp1* does it
; with a linear polynomial.
; 
; They are built-in functions in Matlab; you don't need to write your own.
; Please read their instructions from
; 
; http://www.mathworks.com/access/helpdesk/help/techdoc/index.html
; 
; You will find all necessary functions in the Alphabetical List.

FUNCTION DeMonth, t, y, nan, $
                  MONTH_AVG=y_mn, $
                  MONTH_T=y_mn_t, $
                  RATIO=ratio, $
                  STANDARDIZE=standardize,$
                  WEIGHT=weight, $
                  JULIAN=julian, $
                  DOUBLE=double, $
                  _EXTRA=_extra

  IF KEYWORD_SET(RATIO) AND KEYWORD_SET(STANDARDIZE) THEN $
    MESSAGE, 'ONLY ONE OF RATIO OR STANDARDIZE CAN BE CHOSEN'
  IF N_ELEMENTS(nan) EQ 0 THEN nan=!VALUES.F_NAN
  IF N_ELEMENTS(weight) EQ 0 THEN weight=DBLARR(SIZE(y,/DIM))+1.D

  ;* Save inputs *;
  SAVE, FILENAME='demonth.tmp.sav', t, y, weight, nan

  L1D=0  &  LND=0
  sz = SIZE(y)
  nt = sz[1]
  IF nt NE N_ELEMENTS(t) THEN MESSAGE, 'CHECK TIME'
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
                  y = REFORM(y,nt,m)
                  weight = REFORM(weight,nt,m)
                END
  ENDCASE

  y_mn = MnAve(t,y,nan,WEIGHT=weight,/DOUBLE,$
               JULIAN=julian,_EXTRA=_extra,$
               STDEV=y_stdev0)
  IF KEYWORD_SET(JULIAN) THEN BEGIN
    IF MAX(t) LE JULDAY(1,1,1) THEN $
      MESSAGE, 'INPUT TIME BEING NOT JULIAN'
    t=jd2year(t) ;CALDAT, t, mn
  ENDIF ELSE BEGIN
    IF MAX(t) GE JULDAY(1,1,1) THEN $
      MESSAGE, 'INPUT TIME BEING NOT DECIMAL YEAR'
  ENDELSE
  t0 = (t MOD 1)
  mn = (DINDGEN(12)+0.5)/12.

  IF KEYWORD_SET(DOUBLE) THEN BEGIN
    y_dmn = DBLARR(nt,m)+nan
    y_stdev = DBLARR(nt,m)+nan
  ENDIF ELSE BEGIN
    y_dmn = FLTARR(nt,m)+nan
    y_stdev = FLTARR(nt,m)+nan
  ENDELSE
  FOR j=0L,m-1L DO BEGIN
    data0=[y_mn[11,j],REFORM(y_mn[*,j]),y_mn[0,j]]
    stdev0=[y_stdev0[11,j],REFORM(y_stdev0[*,j]),y_stdev0[0,j]]
    mn0  =[mn[11]-1.,mn,1.+mn[0]]
    ind = WHERE(data0 NE nan, count)
    IF count EQ 14 THEN BEGIN
      y_dmn[*,j]=INTERPOL(data0[ind],mn0[ind],t0,/SPLINE)
      y_stdev[*,j]=INTERPOL(stdev0[ind],mn0[ind],t0,/SPLINE)
    ENDIF ELSE BEGIN
      MESSAGE, 'Missing Month - Use DSSNHM'
    ENDELSE
    ind = WHERE(data0 EQ nan, count)
    IF count GT 0 THEN BEGIN
      y_dmn[ind,j] = nan
      y_stdev[ind,j] = nan
    ENDIF
  ENDFOR

  ind = WHERE(y_dmn EQ nan OR y EQ nan, count)
  CASE (1) OF
    KEYWORD_SET(STANDARDIZE): y_dmn = (y-y_dmn)/y_stdev
    KEYWORD_SET(RATIO):       BEGIN
                                y_mn_t = y_dmn
                                y_dmn = (y-y_dmn)/y_dmn
                              END
    ELSE:                     y_dmn = TEMPORARY(y)-TEMPORARY(y_dmn)
  ENDCASE
  IF count GT 0 THEN y_dmn[ind]=nan

  IF L1D THEN BEGIN
    y_dmn = REFORM(y_dmn[*,0])
    IF N_ELEMENTS(y_mn_t) THEN y_mn_t = REFORM(y_mn_t[*,0])
    y_mn = REFORM(y_mn[*,0])
  ENDIF
  IF LND THEN BEGIN
    y_dmn = REFORM(y_dmn,sz[1:sz[0]])
    IF N_ELEMENTS(y_mn_t) THEN y_mn_t = REFORM(y_mn_t,sz[1:sz[0]])
    y_mn = REFORM(y_mn,[12,sz[2:sz[0]]])
  ENDIF

;   IF NOT KEYWORD_SET(DOUBLE) THEN BEGIN
;     y_dmn = FLOAT(y_dmn)
;     y_mn = FLOAT(y_mn)
;   ENDIF

  ;* Restore inputs *;
  RESTORE, FILENAME='demonth.tmp.sav'
  FILE_DELETE, 'demonth.tmp.sav'

RETURN, y_dmn
END
