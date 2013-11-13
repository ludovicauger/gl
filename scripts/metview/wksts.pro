
FUNCTION STSpecCal, data, t, lon, lat, NAN=nan, PADZERO=padzero, $
                    TSECLEN=tseclen, OVERLAP=overlap, $
                    DT=dt

IF N_ELEMENTS(tseclen) EQ 0 THEN tseclen = 96
IF N_ELEMENTS(overlap) EQ 0 THEN overlap = 60

nt = N_ELEMENTS(t)
nlon = N_ELEMENTS(lon)
nlat = N_ELEMENTS(lat)

IF N_ELEMENTS(dt) EQ 0 THEN dt = ROUND(MEAN(t[1:*]-t))

IF KEYWORD_SET(PADZERO) THEN BEGIN
  ntfft = 2L^CEIL(ALOG10(FLOAT(tseclen))/ALOG10(2.)+(padzero-1))
  nlonfft = 2L^CEIL(ALOG10(FLOAT(nlon))/ALOG10(2.)+(padzero-1))
ENDIF ELSE BEGIN
  ntfft = tseclen
  nlonfft = nlon
ENDELSE

isec = FLOOR(FLOAT(tseclen)/FLOAT(dt))
iovr = FLOOR(FLOAT(overlap)/FLOAT(dt))

freq = FINDGEN(ntfft/2L+1L)/FLOAT(dt)/FLOAT(ntfft)
freq = [freq,-REVERSE(freq[1L:ntfft/2L-1L])]
IF N_ELEMENTS(freq) NE ntfft THEN $
  MESSAGE, 'FREQ DEFINITION ERROR'

wn = -INDGEN(nlonfft/2L+1L)
wn = [wn,-REVERSE(wn[1L:nlonfft/2L-1L])]
IF N_ELEMENTS(wn) NE nlonfft THEN $
  MESSAGE, 'ZONAL WAVENUMBER DEFINITION ERROR'

spec = FLTARR([ntfft,nlonfft,nlat])

j=0
REPEAT BEGIN
  data_ = FLTARR([ntfft,nlonfft,nlat])
  data__ = Detrend(t[j:j+isec-1], data[j:j+isec-1,*,*], nan)
  data_[0:isec-1,0:nlon-1,*]=data__
  data_[0,*,*]=0.
  data_[isec-1,*,*]=0.
  inan = WHERE(data_ EQ nan OR FINITE(data_,/NAN),cnan)
  IF cnan GT 0 THEN data_[inan]=0.
  spec0 = FFT(data_,DIM=2,/INV)
  spec0 = FFT(spec0,DIM=1,/INV)
  spec += ABS(spec0)^2
  j+=isec-iovr
ENDREP UNTIL j+isec GT nt

ifreq = SORT(freq)
freq = freq[ifreq]
spec = spec[ifreq,*,*]

iwn = SORT(wn)
wn = wn[iwn]
spec = spec[*,iwn,*]

RETURN, {STSpc:spec,freq:freq,wn:wn}
END

;======================================================================


PRO SACal, data, lat, SC, AC,nan

IF (SIZE(data))[0] NE 3 THEN MESSAGE, 'data must be 3D'

;* Check whether lat are symmetric about zero *;
ipos = WHERE(lat GE 0,cpos)
IF cpos LT 1 THEN MESSAGE, 'lat does not have positive values'
ineg = WHERE(lat LE 0,cneg)
IF cneg LT 1 THEN MESSAGE, 'lat does not have negative values'
IF cpos NE cneg THEN MESSAGE, 'NPOS LAT NE NNEG LAT'
poslat = lat[ipos]  &  poslat = poslat[SORT(poslat)]
neglat = lat[ineg]  &  neglat = neglat[SORT(-neglat)]
IF MAX(ABS(poslat+neglat)) GT 1E-5 THEN $
  MESSAGE, 'lat are not symmetric about zero'

rdata = REVERSE(data,3)

SC = 0.5*(data+rdata)
AC = 0.5*(data-rdata)

inan = WHERE(data EQ nan OR rdata EQ nan, cnan)
IF cnan GT 0 THEN SC[inan]=nan
IF cnan GT 0 THEN AC[inan]=nan

RETURN
END

FUNCTION FFT_DeMonth, t, data, nan

nt = N_ELEMENTS(t)
freq = FINDGEN(nt)/MEAN(FLOAT(t[1:*])-t)/FLOAT(nt)
data0 = FFT(data,DIM=1)
data0[[10,20,nt-10,nt-20],*,*] = 0. ;* Remove two harmonics of seasonal cycles
data0 = FFT(data0,DIM=1,/INV)

RETURN, data0
END


;======================================================================


FUNCTION WKSTS, data, t, lon, lat, NAN=nan, SORT=sort, $
                NoPreProcess = NoPreProcess, $
                _EXTRA=_extra

IF N_ELEMENTS(nan) EQ 0 THEN nan=!VALUES.F_NAN

;* Save inputs *;
SAVE, FILENAME='wksts.tmp.sav', data, t, lon, lat, nan

;* t = Julian dates
;* data = data[t,lon,lat] or data[t,lon]

L2D = 0
IF SIZE(data,/N_DIM) EQ 2 THEN BEGIN
  PRINT, '  %% WKSTS: 2D data is being processed'
  data_ = data
  data = FLTARR([SIZE(data_,/DIM),2])
  data[*,*,0] = data_
  data[*,*,1] = TEMPORARY(data_)
  lat = [-45,45] ;* dummy
  L2D = 1
ENDIF

IF N_ELEMENTS(lat) EQ 1 THEN IF lat NE 0 THEN $
  MESSAGE, 'LAT has only one element and it is non-zero'

nt = N_ELEMENTS(t)
nlon = N_ELEMENTS(lon)
nlat = N_ELEMENTS(lat)

IF nt MOD 2 THEN BEGIN
  PRINT, '  %% WKSTS: nt must be even to process ...'
  PRINT, '  %%        The last record will be ignored'
  t = t[0:nt-2]
  data = data[0:nt-2,*,*]
  nt += -1
ENDIF

IF NOT L2D THEN BEGIN
  isort = SORT(lat)
  IF NOT KEYWORD_SET(SORT) THEN BEGIN
    dsort = isort[1:*]-isort
    IF MIN(dsort) NE 1 OR MAX(dsort) NE 1 THEN $
      MESSAGE, 'LAT must be monotonically increasing; enable /SORT'
  ENDIF ELSE BEGIN
    data = data[*,*,isort]
    lat  = lat[isort]
  ENDELSE
ENDIF

IF NOT KEYWORD_SET(NoPreProcess) THEN BEGIN
  ;* Deseasonalization *;
  PRINT, '  %% WKSTS: Deseasonalizing - '+CPUTime()
  data0 = DeMonth(t, TEMPORARY(data), nan,MONTH_AVG=mnavg, /JULIAN)
  PltMNAVG, mnavg, lon, lat, /BWHUE, _EXTRA=_extra, $
            PLTNAME='mnavg', NAN=nan
;  data0 = FFT_DeMonth(t, data, nan)

  ;* Detrend *;
  PRINT, '  %% WKSTS: Detrending - '+CPUTime()
  data0 = Detrend(t, TEMPORARY(data0), nan)
ENDIF ELSE data0 = data

;* Space-Time Spectra *;
PRINT, '  %% WKSTS: Getting Raw ST Spectrum - '+CPUTime()
RawSpc = STspecCal(data0, t, lon, lat, NAN=nan, $
                   _EXTRA=_extra)

IF NOT L2D THEN BEGIN
  ;* Get symmetric and anti-symmetric components *;
  SACal, TEMPORARY(data0), lat, SC, AC, nan

  PRINT, '  %% WKSTS: Getting Symmetric ST Spectrum - '+CPUTime()
  SymSpc = STspecCal(TEMPORARY(SC), t, lon, lat, NAN=nan, $
                     _EXTRA=_extra)
  PRINT, '  %% WKSTS: Getting Antisymmetric ST Spectrum - '+CPUTime()
  AsymSpc = STspecCal(TEMPORARY(AC), t, lon, lat, NAN=nan, $
                     _EXTRA=_extra)
  ;* Safety check *;
  IF MAX(ABS(SymSpc.wn - AsymSpc.wn))     GT 1E-5 OR $
     MAX(ABS(SymSpc.freq - AsymSpc.freq)) GT 1E-5 OR $
     MAX(ABS(RawSpc.freq - SymSpc.freq))  GT 1E-5 OR $
     MAX(ABS(RawSpc.wn - SymSpc.wn))      GT 1E-5 THEN BEGIN
       PRINT, MAX(ABS(SymSpc.wn - AsymSpc.wn))
       PRINT, MAX(ABS(SymSpc.freq - AsymSpc.freq))
       PRINT, MAX(ABS(RawSpc.freq - SymSpc.freq))
       PRINT, MAX(ABS(RawSpc.wn - SymSpc.wn))     
       MESSAGE, 'WAVENUMBER OR FREQUENCY AXIS NOT CONSISTENT'
  ENDIF
ENDIF

;* Restore inputs *;
RESTORE, FILENAME='wksts.tmp.sav'
SPAWN, 'rm -f wksts.tmp.sav'

IF L2D THEN BEGIN
  RETURN, {wn:   RawSpc.wn,    $
           freq: RawSpc.freq,  $
           Raw:  REFORM(RawSpc.STspc[*,*,0])}
ENDIF ELSE BEGIN
  RETURN, {wn:   RawSpc.wn,    $
           freq: RawSpc.freq,  $
           Raw:  RawSpc.STspc, $
           Sym:  SymSpc.STspc, $
           Asym: AsymSpc.STspc }
ENDELSE
END
