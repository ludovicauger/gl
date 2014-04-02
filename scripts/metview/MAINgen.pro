#!/usr/bin/ksh
cat<<EOF>MAIN.pro
PRO MAIN

ver = '$1'
;date = ['20000801','20000802','20000803','20000804']
date = [$2]
;res = '125'
res = ''
rplradi=$3

inpath = 'in/'+ver+'/grid'+res+'/'
outpath = 'out/'
inpath = ''
outpath = ''

filesuf = '_'+ver+'_'+date+'.nc'
olrfile = inpath+'olr'+filesuf
tpfile = inpath+'tp'+filesuf

;* Calculate the spectrum of each run *;
FOR j=0,N_ELEMENTS(filesuf)-1 DO BEGIN
  DoWKSTS, outpath, olrfile[j], 'ttr', 'olr'
  DoWKSTS, outpath, tpfile[j], 'prc', 'prconv'
ENDFOR


;* Average of the spectra from different runs *;
;* Note that it is the total symmetric/antisymmetric *;
;* spectrum that is being averaged. Not the anomaly *;
FOR j=0,N_ELEMENTS(filesuf)-1 DO BEGIN
  ncfn=outpath+FILE_BASENAME(olrfile[j],'.nc')+'.wksts.nc'
  PRINT, ncfn
  nc=ReadNetCDF(ncfn)
  IF j EQ 0 THEN BEGIN
    olrsymavg = FLTARR(SIZE(nc.spec2D_symmetric,/DIM))
    olrasymavg = FLTARR(SIZE(nc.spec2D_asymmetric,/DIM))
  ENDIF
  olrwn = nc.wavenumber
  olrfq = nc.frequency
  olrlat = nc.latitude
  olrsymavg += 1./N_ELEMENTS(filesuf)*nc.spec2D_symmetric
  olrasymavg += 1./N_ELEMENTS(filesuf)*nc.spec2D_asymmetric

  ncfn=outpath+FILE_BASENAME(tpfile[j],'.nc')+'.wksts.nc'
  PRINT, ncfn
  nc=ReadNetCDF(ncfn)
  IF j EQ 0 THEN BEGIN
    tpsymavg = FLTARR(SIZE(nc.spec2D_symmetric,/DIM))
    tpasymavg = FLTARR(SIZE(nc.spec2D_asymmetric,/DIM))
  ENDIF
  tpwn = nc.wavenumber
  tpfq = nc.frequency
  tplat = nc.latitude
  tpsymavg += 1./N_ELEMENTS(filesuf)*nc.spec2D_symmetric
  tpasymavg += 1./N_ELEMENTS(filesuf)*nc.spec2D_asymmetric
ENDFOR

PlotWKSTS, olrwn, olrfq, olrlat, olrsymavg, olrasymavg, $
           SMOOTH=LSmooth, /BARROWEND, $
           PLOTN=outpath+'olr_wavfreq_'+ver+'_nens_nmon12', $
           RESAMPLE=5, COLOR_NAN=[128,254]
          ; CLEVELS_SYM_ANOMALY=[]
PlotWKSTS, tpwn, tpfq, tplat, tpsymavg, tpasymavg, $
           SMOOTH=LSmooth, /BARROWEND, $
           PLOTN=outpath+'tp_wavfreq_'+ver+'_nens_nmon12', $
           RESAMPLE=5, COLOR_NAN=[128,254]

RETURN
END


PRO DoWKSTS, outpath, ncfile, prodID, prodname
nc = ReadNetCDF(ncfile, $
                VAR_LIST = ['time','longitude','latitude',prodID], $
                TAG_NAME = ['t','lon','lat',prodname], $
                ATTRIBUTES = ncatt)
t = nc.t
lon = nc.lon
lat = nc.lat
data = (TEMPORARY(nc)).(3)

;* Put time to Julian *;
day0  = (STRSPLIT(ncatt.t.units,/EX))[2]
hour0 = (STRSPLIT(ncatt.t.units,/EX))[3]
t0 = CalDay(/INVERSE,day0,SEP='-',FORMAT='yyyymmdd',HOUR=hour0)
t = t0 + t/24.D

;* Transpose data array to dimension [time,lon,lat]
data = TRANSPOSE(data,[2,0,1])

;* Sort Latitudes *;
isort = SORT(lat)
lat = lat[isort]
data = data[*,*,isort]

;* Scale OLR *;
inan = WHERE(data EQ ncatt.(3).missing_value,cnan)
IF cnan GT 0 THEN data[inan]=!VALUES.F_NAN
data = FLOAT(data)*ncatt.(3).scale_factor + ncatt.(3).add_offset

;* Calculate the 2D spectra *;
result = WKSTS(data, t, lon, lat, NAN=nan,$
               PLTNAME=outpath+FILE_BASENAME(ncfile,'.nc')+'.mnavg')

;* Note that the spectra calculated above may not show the *;
;* planetary waves clearly. When plotting below, the average *;
;* background will be taken out, leaving only the planetary *;
;* wave signautre clearer *;
PlotWKSTS, result.wn, result.freq, lat, result.sym, result.asym, $
           ;/REMOVE_ZERO_FREQ, $
           SMOOTH=LSmooth, /BARROWEND, $
           PLOTN=outpath+FILE_BASENAME(ncfile,'.nc')+'.wksts', $
           RESAMPLE=5, COLOR_NAN=[128,254],$
           OUTANOM=outanom
symanom = outanom.sym
asymanom = outanom.asym

;* Save the spectra (total and anomaly) as NetCDF files *;
RiteNC, outpath+FILE_BASENAME(ncfile,'.nc')+'.wksts.nc', $
        {wavenumber:{value:result.wn,$
                     att:{name:'Wavenumber',unit:'Planetary Wavenumber'}}, $
         frequency:{value:result.freq,att:{name:'Frequency',unit:'1/day'}},$
         latitude:{value:lat,att:{name:'latitude',unit:'degN'}}},$
        {spec2D_symmetric:{value:result.sym,$
                           dim:['frequency','wavenumber','latitude'],$
                           att:{name:'2D Spectrum for Symmetric Component',$
                                unit:STRUPCASE(prodname)+' Power'}},$
         spec2D_asymmetric:{value:result.asym,$
                            dim:['frequency','wavenumber','latitude'],$
                            att:{name:'2D Spectrum for Antisymmetric Component',$
                                 unit:STRUPCASE(prodname)+' Power'}},$
         spec2D_symmetric_anomaly:{value:TRANSPOSE(outanom.sym),$
                                   dim:['frequency','wavenumber'],$
                                   att:{name:'2D Spectrum for Background-Subtracted Symmetric Component, summed over |lat|<15',$
                                   unit:STRUPCASE(prodname)+' log-Power'}},$
         spec2D_asymmetric_anomaly:{value:TRANSPOSE(outanom.asym),$
                                    dim:['frequency','wavenumber'],$
                                    att:{name:'2D Spectrum for Background-Subtracted Anti-symmetric Component, summed over |lat|<15',$
                                    unit:STRUPCASE(prodname)+' log-Power'}}}


RETURN
END
EOF
