PRO PlotST, z, x, y, YRANGE=yrange, $
                     XRANGE=xrange, $
                     YTICKV=ytickv, $
                     _EXTRA=_extra

  IF N_ELEMENTS(xrange) EQ 0 THEN xrange=[-15,15]
  IF N_ELEMENTS(yrange) EQ 0 THEN yrange=[0,MAX(y)]
  IF N_ELEMENTS(ytickv) EQ 0 THEN ytickv=[2,3,4,5,10,20,60]

  PlotContour, z, x, y, _EXTRA=_extra, $
               YRANGE=yrange, XRANGE=xrange, $
;               CLEVELS=clevels_background,$
               YTITLE='Frequency(day!U-1!N)',$
               XTITLE='Wavenumber', $
               BCHARSIZE=0.42*!P.CHARSIZE,$
               BWIDTH=[0.6,1.], BPOS=[1.5,0.], $
               YSTYLE=9, /BWHUE, $
               BTITLE='!8log!X!D10!NPower',$
               BUNITPOS=[7,3]
  ytickn = STRCOMPRESS(STRING(ytickv,FORMAT='(I)'),/REM)
  AXIS, /YSTYLE,YRANGE=yrange, /YAXIS,$
        YTICKS=N_ELEMENTS(ytickv)-1,$
        YTICKV=1./ytickv,YTICKN=ytickn,$
        YTITLE='Period(day)'

  px = !x.window*!d.x_vsize
  sx = px[1] - px[0] + 1
  py = !y.window*!d.y_vsize
  sy = py[1] - py[0] + 1
  cy = !D.Y_CH_SIZE

  x1 = px[0]+0.05*sx
  x2 = px[0]+0.3*sx
  x3 = px[0]+0.7*sx
  x4 = px[0]+0.95*sx
  y1 = py[0]-3.*cy

  ARROW_KFL, x2,y1,x1,y1, /SOLID, THICK=!X.THICK,$
             HSIZE=!d.x_size/45.
  ARROW_KFL, x3,y1,x4,y1, /SOLID, THICK=!X.THICK, $
             HSIZE=!d.x_size/45.
  XYOUTS, 0.5*(x1+x2),y1-1.3*cy,$
          '!8Westward!X',ALIGN=0.5,/DEVICE, $
          CHARSIZE=0.45*!P.CHARSIZE
  XYOUTS, 0.5*(x3+x4),y1-1.3*cy,$
          '!8Eastward!X',ALIGN=0.5,/DEVICE, $
          CHARSIZE=0.45*!P.CHARSIZE

RETURN
END

PRO PlotWKSTS, wn, freq, lat, Sym3D, Asym3D, $
               REMOVE_ZERO_FREQ=remove_zero_freq, $
               DIFFSMOOTH=diffsmooth, PLOTNAME=plotname, $
               CLEVELS_BACKGROUND=clevels_background,$
               CLEVELS_SYM_ANOMALY=clevels_sym_anomaly,$
               CLEVELS_ASYM_ANOMALY=clevels_asym_anomaly,$
               _EXTRA=_extra,FILTFCT=filtfct,$
               BACKSMOOTH=backsmooth, $
               OUTANOMALY=outanomaly

  ;Sym3D = Sym3D[freq,wn,lat]
  ;Asym3D = Asym3D[freq,wn,lat]

  IF KEYWORD_SET(filtfct) THEN BEGIN
    filter = CALL_FUNCTION(FILTFCT, N_ELEMENTS(freq), $
                           N_ELEMENTS(wn), 2, 0.5/MAX(freq),$
                           /SORT,_EXTRA=_extra)
    filter = REFORM(filter[*,*,*,0])
  ENDIF

  IF N_ELEMENTS(clevels_background) EQ 0 THEN $
    clevels_background=[9.5,10.,10.5,11.,11.5,12.]
  IF N_ELEMENTS(clevels_sym_anomaly) EQ 0 THEN $
    clevels_sym_anomaly=KEYWORD_SET(DIFFSMOOTH) ? $
      [.1,.15,.2,.25,.3,.4,.5,.6] : $
      [.15,.2,.25,.3,.5,.8]
  IF N_ELEMENTS(clevels_asym_anomaly) EQ 0 THEN $
    clevels_asym_anomaly=KEYWORD_SET(DIFFSMOOTH) ? $
      [.04,.06,.08,.10,.12,.14] : $
      [.06,.09,.12,.16,.2,.27,.34]

  IF N_ELEMENTS(BACKSMOOTH) EQ 0 THEN backsmooth=5

  latlim=15.
  slatlim= ' {!9S|F(q!X!Dlat!N)|!U2!N<'+$
           STRING(latlim,FORMAT='(I2)')+'}'
  ilat = WHERE(ABS(lat) LE ABS(latlim),clat)
  IF clat EQ 0 THEN MESSAGE, 'No data in |lat|<15'
  sym=TRANSPOSE(ALOG10(TOTAL(Sym3D[*,*,ilat],3)))  ;* Sum over lat
  asym=TRANSPOSE(ALOG10(TOTAL(Asym3D[*,*,ilat],3)))  ;* Sum over lat

  ;* Remove zero frequency *;
  IF KEYWORD_SET(REMOVE_ZERO_FREQ) THEN BEGIN
    ifreq=WHERE(freq NE 0,cfreq)
    freq = freq[ifreq]
    sym=sym[*,ifreq]
    asym=asym[*,ifreq]
    IF KEYWORD_SET(filtfct) THEN filter=filter[*,ifreq,*]
  ENDIF

  ;* Calculate the background space-time spectrum *;
  avg = 0.5*(sym+asym)
  IF backsmooth GT 0 THEN avg=LEEFILT(avg,backsmooth)

  ;* Difference the symmetric and antisymmetric *;
  ;* spectra from the background *;
  symanom = sym-avg
  asymanom = asym-avg
  IF N_ELEMENTS(DIFFSMOOTH) GT 0 THEN BEGIN
    symanom = LEEFILT(symanom,diffsmooth)
    asymanom = LEEFILT(asymanom,diffsmooth)
  ENDIF
  outanomaly={sym:symanom,asym:asymanom}

  IF N_ELEMENTS(plotname) GT 0 THEN SetPlot, plotname
  DEVICE, XOFFSET=-0.55, /INCHES  
  !P.CHARSIZE = 3.
  !P.MULTI = [0,1,3]
  PlotST, sym, wn, freq, _EXTRA=_extra, $
          CLEVELS=clevels_background, FORMAT='(F4.1)',$
          TITLE='Symmetric component (S)'+slatlim

  PlotST, asym, wn, freq, _EXTRA=_extra,  $
          CLEVELS=clevels_background, FORMAT='(F4.1)', $
          TITLE='Anti-symmetric component (A)'+slatlim

  PlotST, avg, wn, freq, _EXTRA=_extra,  $
          CLEVELS=clevels_background, FORMAT='(F4.1)',$
          TITLE='Background B=LeeFilter[(S+A)/2,'+ $
                STRCOMPRESS(STRING(backsmooth,$
                            FORMAT='(I2)'),/REM)+']'$
                +slatlim

  PlotST, symanom, wn, freq, _EXTRA=_extra,  $
          CLEVELS=clevels_sym_anomaly, $
          TITLE='S-B'
  h = [8., 12., 25., 50., 90.]
  FOR j=0,N_ELEMENTS(h)-1 DO BEGIN
    RG = RossbyG(wn,h[j],1)
    LOADCT, 0, /SILENT
    OPLOT, wn, Kelvin(wn,h[j]), COLOR=150, LINESTYLE=5
    OPLOT, wn, RG.zero, COLOR=150, LINESTYLE=5
    OPLOT, wn, RG.plus, COLOR=150, LINESTYLE=5
  ENDFOR
  LOADCT, 38, /SILENT
  IF KEYWORD_SET(filtfct) THEN BEGIN
    FOR j=0,(SIZE(filter,/DIM))[0]-1 DO BEGIN
      Contour, TRANSPOSE(filter[j,*,*]), wn, freq, $
               /OVERPLOT,LEVEL=[0.5], C_COLORS=[30],$
               C_THICK=2.*!P.THICK
    ENDFOR
  ENDIF

;   PLOTS, [1,1,5,5,1],[1/96.,1/30.,1/30.,1/96.,1/96.], $
;          COLOR=30, THICK=1.5*!P.THICK
;   wn0 = FINDGEN(11)-10.
;   curf1 = (RossbyG(wn0,8.,1)).zero
;   curf2 = (RossbyG(wn0,90.,0)).zero
;   PLOTS, [wn0,REVERSE(wn0),wn0[0]],$
;          [curf1,REVERSE(curf2),curf1[0]], $
;          COLOR=240, THICK=1.5*!P.THICK

  PlotST, asymanom, wn, freq, _EXTRA=_extra,  $
          CLEVELS=clevels_asym_anomaly, $
          TITLE='A-B'
  FOR j=0,N_ELEMENTS(h)-1 DO BEGIN
    RG2 = RossbyG(wn,h[j],2)
    LOADCT, 0, /SILENT
    OPLOT, wn, RG2.plus, COLOR=150, LINESTYLE=5
    RG1 = RossbyG(wn,h[j],0)
    ipos = WHERE(wn GE 0,cpos)
    ineg = WHERE(wn LE 0,cneg)
    LOADCT, 0, /SILENT
    OPLOT, wn[ipos], RG1.plus[ipos], COLOR=150, LINESTYLE=5
    OPLOT, wn[ineg], RG1.minus[ineg], COLOR=150, LINESTYLE=1
    ineg = WHERE(wn LE 0 AND wn GE 10,cneg)
  ENDFOR
  LOADCT, 38, /SILENT
  IF KEYWORD_SET(filtfct) THEN BEGIN
    FOR j=0,(SIZE(filter,/DIM))[0]-1 DO BEGIN
      Contour, TRANSPOSE(filter[j,*,*]), wn, freq, $
               /OVERPLOT,LEVEL=[0.5], C_COLORS=[30],$
               C_THICK=2.*!P.THICK
    ENDFOR
  ENDIF

  IF N_ELEMENTS(plotname) GT 0 THEN SetPlot, /CLOSE

RETURN
END
