; FUNCTION Product, Y
;   ny=N_ELEMENTS(Y)
;   IF ny GT 1 THEN BEGIN
;     prod=1.
;     FOR i=0,ny-1 DO BEGIN
;       prod*=Y[i]
;     ENDFOR
;     RETURN, prod
;   ENDIF ELSE RETURN,Y
; END

;* Centering along the first dimension by default, or the dimension specified by DIMENSION *;
;* X must be 2D, say X=X(t,p), t=time, p=space. If nan is undefined, then it is assume that
;* there is no missing data. Weight is optional. If undefined, then an internal weight of 
;* unity will be created for later calculation *;
FUNCTION NanCenter, X, nan, WEIGHT=w0, $
                    MEAN=mean, STDEV=stdev, $
                    STDERR=stderr, COUNT=count, $
                    EFFCNT=aux3, DIMENSION=dimension, $
                    DOUBLE=double, NORMWGT=normwgt

;outmean = KEYWORD_SET(MEAN)
;outstdev = KEYWORD_SET(STDEV)

IF N_ELEMENTS(nan) EQ 0 THEN $
   nan = !VALUES.F_NAN

sz1 = SIZE(X)

;* Default weighting *;
IF N_ELEMENTS(w0) EQ 0 THEN  $
     w0 = DBLARR(sz1[1:sz1[0]]) + 1.D

;* Save inputs *;
savfn = 'nancenter.tmp.sav'
;savfn = 'nancenter.tmp.'+$
;        STRCOMPRESS(STRING(SYSTIME(1),FORMAT='(I)'),/REM)+'.sav'
SAVE, FILENAME=savfn, X, nan, w0

X = DOUBLE(TEMPORARY(X))
w0 = DOUBLE(TEMPORARY(w0))
nan = DOUBLE(nan)

;* Make X 2D if it is 1D *;
IF sz1[0] EQ 1 THEN BEGIN
  X1 = DBLARR([sz1[1],2])+nan
  X1[*,0]  = X
  X = TEMPORARY(X1)
  w1 = DBLARR([sz1[1],2])
  w1[*,0]  = w0
  w0 = TEMPORARY(w1)
  L1D = 1
ENDIF ELSE L1D = 0

;* Transpose index *;
IF N_ELEMENTS(dimension) GT 0 THEN BEGIN
  IF dimension LE 0 THEN BEGIN
    MESSAGE, 'DIMENSION must be > 0'
  ENDIF
  dim_ind = dimension-1
  IF dim_ind GT 0 THEN BEGIN
    t_ind          = INDGEN(sz1[0])
    t_ind[0]       = dim_ind
    t_ind[1:dim_ind] += -1
    X   = TRANSPOSE(X, t_ind)
    w0  = TRANSPOSE(w0,t_ind)
  ENDIF
ENDIF

;* Size of X *;
sz = SIZE(X)
nt = sz[1]  &  m = Product(sz[2:sz[0]])

;* Make it 2D *;
IF sz[0] GT 2 THEN BEGIN
  X  = REFORM(X,nt,m)
  w0 = REFORM(w0,nt,m)
ENDIF

;* Make use of the weight to ignore NaN *;
id0 = WHERE(X EQ nan OR FINITE(X,/NAN) OR $
           w0 EQ nan OR FINITE(w0,/NAN), cc0)
IF cc0 NE 0 THEN BEGIN
  w0[id0]=0.D
  X[id0]=0.D
ENDIF
IF MAX(ABS(w0)) EQ 0.D THEN BEGIN
  RESTORE, FILENAME=savfn
  FILE_DELETE, savfn
;  PRINT, '  %% WARNING - NanCenter: Null data set'
  mean  = FLTARR(sz[2:sz[0]])+nan
  stdev = FLTARR(sz[2:sz[0]])+nan
  stderr= FLTARR(sz[2:sz[0]])+nan
  aux3  = FLTARR(sz[2:sz[0]])
  count = INTARR(sz[2:sz[0]])
  RETURN, FLTARR(sz[1:sz[0]])+nan
ENDIF

;* Normalize to give effective number of sample *;
IF KEYWORD_SET(NORMWGT) THEN BEGIN
  IF MIN(w0) NE MAX(w0) THEN BEGIN
    maxv = MAX(w0,DIMENSION=1)
    id1=WHERE(maxv EQ 0.D, COMPLEMENT=idc1, cc1)
    w0[*,idc1] *= 1./TRANSPOSE(REBIN(maxv[idc1],m-cc1,nt))
  ENDIF
ENDIF

;* Auxillary matrix *;
aux3 = TOTAL(w0,1,/DOUBLE) ;* effective count
id2  = WHERE(aux3 EQ 0., cc2)
IF cc2 NE 0 THEN aux3[id2]=(MACHAR(DOUBLE=double)).eps

;* Number of counts *;
count = TOTAL(DOUBLE(w0 GT MAX(w0)*(MACHAR(DOUBLE=double)).eps),1,$
              /INTEGER) 
ineg = WHERE(count LT 0, cneg)
IF cneg GT 0 THEN BEGIN
  PRINT, DOUBLE(w0 GT MAX(w0)*(MACHAR(DOUBLE=double)).eps)
  RESTORE, FILENAME=savfn
  FILE_DELETE, savfn
  STOP
ENDIF

;* Mean *;
mean = TOTAL(X*w0,1,/DOUBLE)/aux3
stdev = SQRT(( TOTAL(X*X*w0,1,/DOUBLE)/aux3 - mean^2.D ) / $
       ( 1.D - 1.D/aux3 ))
stderr = stdev/SQRT(aux3)
IF cc2 NE 0 THEN aux3[id2]=0.D

;* Reset NaN values *;
IF cc2 NE 0 THEN BEGIN
  mean[id2]=nan  &  stdev[id2]=nan  & stderr[id2]=nan
ENDIF

;* Remove the center *;
X0 = X - TRANSPOSE(REBIN(mean,m,nt))

IF cc0 NE 0 THEN X0[id0]=nan

;* Make it back to input dimensions *;
IF sz[0] GT 2 THEN BEGIN
  X      = REFORM(X ,    sz[1:sz[0]])
  w0     = REFORM(w0 ,   sz[1:sz[0]])
  X0     = REFORM(X0,    sz[1:sz[0]])
  mean   = REFORM(mean,  sz[2:sz[0]])
  stdev  = REFORM(stdev, sz[2:sz[0]])
  stderr = REFORM(stderr,sz[2:sz[0]])
  aux3   = REFORM(aux3,  sz[2:sz[0]])
  count  = REFORM(count, sz[2:sz[0]])
ENDIF
IF N_ELEMENTS(dimension) GT 0 THEN BEGIN
  IF dim_ind GT 0 THEN BEGIN
    X0   = TRANSPOSE(X0,SORT(t_ind))
  ENDIF
ENDIF

IF L1D THEN BEGIN
  X      = REFORM(X[*,0])
  w0     = REFORM(w0[*,0])
  X0     = REFORM(X0[*,0])
  mean   = mean[0]
  stdev  = stdev[0]
  stderr = stderr[0]
  aux3   = aux3[0]
  count  = count[0]
ENDIF

IF NOT KEYWORD_SET(DOUBLE) THEN BEGIN
  X0     = FLOAT(X0)
  mean   = FLOAT(mean)
  stdev  = FLOAT(stdev)
  stderr = FLOAT(stderr)
ENDIF

;* Restore inputs *;
RESTORE, FILENAME=savfn
FILE_DELETE, savfn

;IF outmean THEN X0=mean
;IF outstdev THEN X0=stdev

RETURN, X0
END
