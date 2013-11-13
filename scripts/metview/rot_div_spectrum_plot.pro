#!/usr/bin/ksh
cat<<EOF>MAIN.pro
PRO MAIN
;Code to read in Nils Wedi's KE spectra output
; run as: .r read_spectrum within idl 

; image resolution
res=[700,700]

level=['$1']
approx_pres=['$1']

;where input files are kept
expid=['$3']

filename=['curv.$1.rot.div.dat']
num_vals=[$2]

;initialise arrays
log_n=fltarr(n_elements(filename),max(num_vals))
totalKE=fltarr(n_elements(filename),max(num_vals))

log_n[*,*]=-999.9
totalKE[*,*]=-999.9

;read in data
for j=0, n_elements(filename)-1 do begin
  GET_LUN, U
  OPENR, U, filename[j]
  
  
  for i = 0,(num_vals[j]-1)  do begin
    readf, U, t1,t4
    
    ;fill the arrays
    log_n[j,i]=t1
    ; factor 0.5 comes from the fact that spectra program computes log10(T^2)=2*log10(T)
    ;totalKE[j,i]=0.5*t4
    ; this is the power density spectrum
    totalKE[j,i]=t4
  
  endfor
  
  FREE_LUN, U
endfor

print, 'log_n, totalKE'

for j=0, n_elements(filename)-1 do begin
  for i = 0,(max(num_vals)-1)  do begin
    print, log_n[j,i], totalKE[j,i]
  endfor
endfor

;plot spectrum

;general settings to make plots less ugly
!P.charsize=1.6
!P.charthick=3
!P.thick=3
!P.font=1
!x.thick = 3
!y.thick = 3
!z.thick = 3

;ptype='png'
!x.margin=[6,4]
!y.margin=[4,4]
ptype='eps'
image_name='kespectra_'+expid+'_YEAR_'+level+'.ps'
t=0
@image_setup.pro

loadct,39
;tek_color
!p.background=255
!p.color=0

lowerx=1
upperx=10000
col_fac=23.

indgood=WHERE(log_n[0,*] gt -999.)
x_coord= 10.0^(log_n[0,indgood]) ;!Pi*6400./10.0^(log_n[0,indgood])
plot,x_coord,totalKE[0,indgood], /xlog, xtitle='Spectral number', ytitle='log(PSI(Z))',/nodata, $
  xrange=[lowerx,upperx], xstyle=9, yrange=[-3.,9.], ystyle=1

colors=[2*col_fac,3*col_fac,4*col_fac]
;colors=[2*col_fac,3*col_fac]
lines=[0,1,2]
;lines=[0,1]

for j=0, n_elements(filename)-1 do begin
  indgood=WHERE(log_n[j,*] gt -999.)
  x_coord=10.0^(log_n[j,indgood]);!Pi*6400./10.0^(log_n[j,indgood])
  oplot,x_coord,totalKE[j,indgood],linestyle=j,color=(j+2)*col_fac,THICK=7
;  LEGEND, expid, /right, /top, color=colors, linestyle=lines,THICK=7
;  xyouts,0.68,0.85-0.02*j,''+expid[j]+' (~'+approx_pres+'hPa)',/normal, charsize=1.9,color=(j+2)*col_fac
endfor

plot_k='T'
;plot power-laws for comparison
if plot_k eq 'T' then begin
  ;generate a k^-3 line
  x=findgen(5)
;  c=4.8
  c=7.8
  y=-3.*x + c
  oplot,10.0^(x),y,THICK=7

  xyouts, 0.8,0.15,'k!E-3',/normal, charsize=2.0
  
  ;generate a k^-5/3 line
  x=findgen(5)
;  c=2.8
  c=8.0
  y=-(5./3.)*x + c
  oplot,10.0^(x),y,THICK=7

  xyouts, 0.8,0.45,'k!E-5/3',/normal, charsize=2.0

  ;generate a k^-1 line
  x=findgen(5)
;  c=2.8
  c=7.5
  y=-1.9*x + c
  oplot,10.0^(x),y,THICK=7

  xyouts, 0.8,0.33,'k!E-1.9',/normal, charsize=2.0


endif

;axis for approx. grid spacing
AXIS, 1, 9, /save, $
              xaxis=1, xrange=[!Pi*6400./lowerx,!Pi*6400./upperx], $
              xtitle="Equivalent grid/km", xstyle=1, /xlog



xyouts, 0.5,0.97,'Global variance (power density spectrum in m^2)', alignment=0.5, charsize=2.0,/normal


@image_close.pro

end
EOF
