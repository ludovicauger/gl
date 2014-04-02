;-------------------------------------------------------------------------;
;Filename: PlotContour
;-------------------------------------------------------------------------;
;-------------------------------------------------------------------------;
;Description:  This file contains the necessary tool for making a colorful
;              contour plot: 1. The re-definition of the machine color
;              function; 2. The function to draw a color bar alongside
;              of the contour plot.
;Subroutines:  ContourBar - Color bar for contour plots
;              InitHue - Machine color function
;              White_Black - Stretched Black-White function
;              PlotContour - Main routine to make the colorful contour


;-------------------------------------------------------------------------;
;Procedure: ContourBar
;-------------------------------------------------------------------------;
;Description:  This procedure is tailor made to draw legend bars in the
;              neighbourbood of the coutour plot.
;                The contour bar is by default horizontal.
;Arguments:    startx, starty - Position where the colour bar
;                               starts in the window
;              stepx, stepy   - Intervals for x- and y-position to go
;Keywords:     LEV - Contour Levels
;              COL_V - Colour function
;              VERT - If set, vertical bar will be used
;              LTITLE - title on the left side (top)
;              RTITLE - title on the right side(bottom)
;              DEVICE - use 1 for pixel space, e.g., (500, 200, 20,20),
;                           0 for normalized space (0.1, 0.1..)
;              ISSTRING - Whether LEV is string
;              INT - Whether LEV should be treated as Integers
;              DEVICE - If set, use DEVICE values
;              UNIT - Unit for the scale in the colour bar
;              ISTEP - Steps to show legends along the bar
;              SCALE
;              CHARSIZE - Size of the characters in the legend
;              _EXTRA - Keyword Inheritance
;Author:       Unknown
;Editor:       King-Fai Li, ESE Caltech
;Modification History:
;    - Aug 2006, written by King-Fai Li, ESE Caltech

PRO ContourBar, startx, starty, stepx, stepy,  $
                LEV = lev, COL_V = col_v,      $
                COL_NAN = col_nan,             $
                VERT = VERT,                   $
                LTITLE = T1, RTITLE = T2,      $
                ISSTRING = ISSTRING,           $
                DEVICE = DEVICE,               $
                BTITLE = unit,                 $
                BORDER = border, INT = int,    $
                ISTEP = istep, SCALE = scale,  $
                _EXTRA = other,                $
                BCHARSIZE = charsize,          $
                BFORMAT = format,              $
                BUNITPOS = bupos,              $
                BTICKLEN = bticklen,           $
                BTAGPOS = btagpos,             $
                BARROWEND = barrowend,         $
                BARROWLENGTH = barrowlength

X = [startx, startx + stepx, startx + stepx, startx]
Y = [starty, starty, starty + stepy, starty + stepy]

;default setup
hv = 0 ; default horizontal layout
UseTAG = 0
UseString = 0
; by default, it's horizontal, user can set it up as vertical
IF KEYWORD_SET(VERT) THEN hv = 1
IF KEYWORD_SET(ISSTRING) THEN UseString = 1
numlev=n_elements(lev)-1

;* Default color function. Exhaust the 255 color scale. *;
IF NOT KEYWORD_SET(COL_V) THEN col_v  = (FINDGEN(numlev + 1)/numlev)*(252)

;print, 'In cbar.pro:  lev=', lev

IF KEYWORD_SET(DEVICE) THEN BEGIN
;
  IF hv EQ 0 THEN BEGIN ; horozontal
        IF KEYWORD_SET(T1) THEN XYOUTS, X(0), Y(0) + stepy * 2, T1, /DEVICE, CHARSIZE = charsize
        IF KEYWORD_SET(T2) THEN XYOUTS, X(0)+stepx*(numlev-1), Y(0)+stepy*2, T2, /DEVICE, CHARSIZE = charsize
  ENDIF

  IF hv EQ 1 THEN BEGIN ; vertical
        IF KEYWORD_SET(T1) THEN XYOUTS, X(0)+stepx*2, Y(0) + stepy/2, T1, $
          /DEVICE, ORIENTATION = 270, CHARSIZE = charsize
        IF KEYWORD_SET(T2) THEN XYOUTS, X(0)+stepx*2, Y(0)-stepy*numlev, T2, $
          /DEVICE, ORIENTATION = 270, CHARSIZE = charsize
  ENDIF

; color bar tags
  IF KEYWORD_SET(lev) THEN BEGIN
        UseTAG = 1
  ENDIF

; scale the lev values and unit
  IF KEYWORD_SET(scale) THEN BEGIN
        lev = lev*scale
        rev_scale=1.0/scale
       unit = strcompress(strtrim(string(rev_scale,format='(F11.4)'),2),/remove_all)+' '+unit
  ENDIF

  IF N_ELEMENTS(format) EQ 0 THEN format = "(F6.1)"
  IF N_ELEMENTS(bupos)  EQ 0 THEN bupos = [0.,0.]
  IF N_ELEMENTS(btagpos)  EQ 0 THEN btagpos = [0.,0.]
  IF N_ELEMENTS(bticklen)  EQ 0 THEN bticklen = 1.
  IF N_ELEMENTS(barrowlength)  EQ 0 THEN barrowlength = 1.
  CASE N_ELEMENTS(barrowend) OF
    0: barrowend = [0,0]
    1: barrowend = KEYWORD_SET(BARROWEND)?[1,1]:[0,0]
    ELSE:
  ENDCASE

;* plot the color bar. Each loop draw a box with color
  FOR k = 0, numlev-1 DO BEGIN
    POLYFILL, X, Y, COLOR = col_v[k] , /DEVICE
;    IF KEYWORD_SET(border) AND k EQ 0 THEN BEGIN
;       XX=[X,X[0]]
;       YY=[Y,Y[0]]
;       PLOTS, XX,YY,/DEVICE,COLOR=255,THICK=0.8*!P.THICK
;    ENDIF
    IF hv EQ 0 THEN BEGIN
          X = stepx + X ;horizontal
    ENDIF
    IF hv EQ 1 THEN BEGIN
      Y = Y + stepy ;vertical
    ENDIF
  ENDFOR

  ;* Draw NAN arrows *;
  IF KEYWORD_SET(TOTAL(BARROWEND)) THEN BEGIN
    IF hv EQ 1 THEN BEGIN  ; vertical
      ;arrowlen=barrowlength*MIN([0.1*numlev,0.4]*stepy)
      arrowlen=barrowlength*0.06*numlev*stepy
      IF KEYWORD_SET(BARROWEND[0]) THEN BEGIN
        POLYFILL, startx+[0.,0.5*stepx,stepx,0.],$
                  starty+[0.,-arrowlen,0.,0.],$
                  /DEVICE,COLOR=col_nan[0]
      ENDIF
      IF KEYWORD_SET(BARROWEND[1]) THEN BEGIN
        POLYFILL, startx+[0.,0.5*stepx,stepx,0.],$
                  starty+numlev*stepy+[0.,arrowlen,0.,0.],$
                  /DEVICE,COLOR=col_nan[1]
      ENDIF
    ENDIF ELSE BEGIN
      ;arrowlen=barrowlength*MIN([0.06*numlev,0.4]*stepx)
      arrowlen=barrowlength*0.04*numlev*stepx
      IF KEYWORD_SET(BARROWEND[0]) THEN BEGIN
        POLYFILL, startx+[0.,-arrowlen,0.,0.],$
                  starty+[0.,0.5*stepy,stepy,0.],$
                  /DEVICE,COLOR=col_nan[0]
      ENDIF
      IF KEYWORD_SET(BARROWEND[1]) THEN BEGIN
        POLYFILL, startx+numlev*stepx+[0.,arrowlen,0.,0.],$
                  starty+[0.,0.5*stepy,stepy,0.],$
                  /DEVICE,COLOR=col_nan[1]
      ENDIF
    ENDELSE
  ENDIF


  ;* Draw border line *;
  IF hv EQ 1 THEN BEGIN  ; vertical
    XX = [startx, startx+stepx, startx+stepx, startx, startx]
    YY = [starty, starty, starty+numlev*stepy, starty+numlev*stepy, starty]
    PLOTS, XX,YY,/DEVICE,COLOR=255,THICK=!X.THICK
    IF KEYWORD_SET(TOTAL(BARROWEND)) THEN BEGIN
      IF KEYWORD_SET(BARROWEND[0]) THEN BEGIN
        PLOTS, startx+[0.,0.5*stepx,stepx,0.],$
                  starty+[0.,-arrowlen,0.,0.],$
                  /DEVICE,COLOR=255,THICK=!X.THICK
      ENDIF
      IF KEYWORD_SET(BARROWEND[1]) THEN BEGIN
        PLOTS, startx+[0.,0.5*stepx,stepx,0.],$
               starty+numlev*stepy+[0.,arrowlen,0.,0.],$
               /DEVICE,COLOR=255,THICK=!X.THICK
      ENDIF
    ENDIF
  ENDIF ELSE BEGIN
    XX = [startx, startx+numlev*stepx, startx+numlev*stepx, startx, startx]
    YY = [starty, starty, starty+stepy, starty+stepy, starty]
    PLOTS, XX,YY,/DEVICE,COLOR=255,THICK=!X.THICK
    IF KEYWORD_SET(TOTAL(BARROWEND)) THEN BEGIN
      IF KEYWORD_SET(BARROWEND[0]) THEN BEGIN
        PLOTS, startx+[0.,-arrowlen,0.,0.],$
               starty+[0.,0.5*stepy,stepy,0.],$
               /DEVICE,COLOR=255,THICK=!X.THICK
      ENDIF
      IF KEYWORD_SET(BARROWEND[1]) THEN BEGIN
        PLOTS, startx+numlev*stepx+[0.,arrowlen,0.,0.],$
               starty+[0.,0.5*stepy,stepy,0.],$
               /DEVICE,COLOR=255,THICK=!X.THICK
      ENDIF
    ENDIF
  ENDELSE

  ;======================= LEGEND ====================;
; label the contour bar every ISTEP
  IF hv EQ 0 THEN BEGIN  ; horizontal
;        X = [startx+stepx, startx+2*stepx, startx+2*stepx, startx+stepx]
        X = [startx, startx+stepx, startx+stepx, startx]
        Y = [starty, starty, starty+stepy, starty+stepy]
  ENDIF ELSE BEGIN       ; vertical
        X = [startx, startx+stepx, startx+stepx, startx]
        Y = [starty, starty, starty+1*stepy, starty+1*stepy]
  ENDELSE

  if n_elements(istep) eq 0 then istep=2
  FOR k = 0, numlev DO BEGIN

    ;* If slev is supplied, print all *;
    IF UseString EQ 1 THEN GOTO, addlegend

    IF (k MOD 2) EQ 1 THEN GOTO, skiplegend

    addlegend:
    IF hv EQ 0 THEN BEGIN  ; horizontal
     IF UseTAG EQ 1 THEN BEGIN
       IF UseString EQ 1 THEN BEGIN
         XYOUTS,X(0)+0.4*stepx*btagpos[0],$
           Y(0)-0.1*stepy*(1.-btagpos[1])-1.2*!D.Y_CH_SIZE, strtrim(LEV(k),2), $
           /DEVICE,color=255,alignment=0.5, _extra=other, $
           CHARSIZE = charsize
       ENDIF
       if keyword_set(int) then begin
             IF UseString EQ 0 THEN $
               XYOUTS, X(0)+0.4*stepx*btagpos[0], $
               Y(0) - 0.1*stepy*(1.-btagpos[1])-1.2*!D.Y_CH_SIZE, $
           strtrim(string(LEV(k)+(lev(k) gt 0.0)*0.001,format='(I6)'),2),$
               /DEVICE,color=255,alignment=0.5, _extra=other, $
               CHARSIZE = charsize
       endif else begin
             IF UseString EQ 0 THEN $
                 XYOUTS, X(0)+0.4*stepx*btagpos[0], $
                 Y(0) - 0.1*stepy*(1.-btagpos[1])-1.2*!D.Y_CH_SIZE, $
             strtrim(string(LEV(k),format=format),2), $
;            strtrim(string(LEV(k),format='(F5.2)'),2),$
                /DEVICE,color=255,alignment=0.5, _extra=other, $
                CHARSIZE = charsize
       endelse
     ENDIF
     ;* Add ticks *;
     IF UseString EQ 1 AND STRTRIM(LEV(k),2) NE '' AND $
     k NE 0 AND k NE numlev AND bticklen GT 0. THEN BEGIN
         ticks = [Y[0],Y[0]+0.2*stepy*bticklen]
         PLOTS, [X[0],X[0]],ticks[SORT(ticks)], $
                COLOR = 255, THICK = !X.THICK,$
                /DEVICE
         ticks = [Y[3]-0.2*stepy*bticklen,Y[3]]
         PLOTS, [X[0],X[0]], ticks[SORT(ticks)], $
                COLOR = 255, THICK = !X.THICK,$
                /DEVICE
     ENDIF
    ENDIF

    IF hv EQ 1 THEN BEGIN ; vertical
         CASE k OF
                0: ytrim = 0.
           numlev: ytrim = 0.7
             ELSE: ytrim = 0.3
         ENDCASE
         IF UseTAG EQ 1 THEN BEGIN
          IF UseString EQ 1 THEN BEGIN
              XYOUTS, X(1)+0.4*stepx*(1.+btagpos[0]), $
                      Y(0)-(ytrim-btagpos[1])*!D.Y_CH_SIZE, $
                      LEV(k),/DEVICE,color=255,alignment=0, $
                      CHARSIZE = charsize
          ENDIF
          if keyword_set(int) then begin
            IF UseString EQ 0 THEN BEGIN
               XYOUTS, X(1)+0.4*stepx*(1.+btagpos[0]), $
               Y(0)-(ytrim-btagpos[1])*!D.Y_CH_SIZE, $
               strtrim(string(LEV(k)+(lev(k) gt 0.0)*0.001,format='(I6)'),2),$
                   /DEVICE,color=255,alignment=0., _extra=other, $
                   CHARSIZE = charsize
            ENDIF
          endif else begin
            IF UseString EQ 0 THEN BEGIN
              XYOUTS, X(1)+0.4*stepx*(1.+btagpos[0]), $
              Y(0)-(ytrim-btagpos[1])*!D.Y_CH_SIZE, $
              strtrim(string(LEV(k),format=format),2), $
              /DEVICE,color=255,alignment=0., _extra=other, $
              CHARSIZE = charsize
            ENDIF
          endelse
         ENDIF
         ;* Add ticks *;
         IF UseString EQ 1 AND STRTRIM(LEV(k),2) NE '' AND $
         k NE 0 AND k NE numlev AND bticklen GT 0. THEN BEGIN
           ticks = [X[0],X[0]+0.2*stepx*bticklen]
           PLOTS, ticks[SORT(ticks)],[Y[0],Y[0]], $
                  COLOR = 255, THICK = !X.THICK,$
                  /DEVICE
           ticks = [X[1]-0.2*stepx*bticklen,X[1]]
           PLOTS, ticks[SORT(ticks)],[Y[0],Y[0]], $
                  COLOR = 255, THICK = !X.THICK,$
                  /DEVICE
         ENDIF
    ENDIF

    skiplegend:
    IF hv EQ 0 THEN X = stepx + X ;horizontal
        IF hv EQ 1 THEN Y = Y + stepy ;vertical

  ENDFOR


; contour bar title
  IF KEYWORD_SET(unit) THEN BEGIN
    IF hv EQ 0 THEN BEGIN ;; horizntal bar

     XYOUTS, startx+stepx*(numlev+1)+!D.X_CH_SIZE*(1.+bupos[0]), $
             starty+0.5*(stepy-!D.Y_CH_SIZE)-!D.Y_CH_SIZE*(1.-bupos[1]) ,   $
             strtrim(unit,2), /DEVICE,color=255,alignment=0.5, $
             _extra=other, CHARSIZE = 1.1*charsize ;
;       put the ubit at the bottom of the bar
    ENDIF
    IF hv EQ 1 THEN BEGIN ;vertical bar

     XYOUTS, startx+0.5*(stepx-STRLEN(strtrim(unit,2))*!D.X_CH_SIZE)+!D.X_CH_SIZE*bupos[0], $
             starty+stepy*numlev+0.5*!D.Y_CH_SIZE*(1.+bupos[1]),  $
             strtrim(unit,2), /DEVICE,color=255, ALIGNMENT=0.5, $
             _extra=other, CHARSIZE = 1.1*charsize
    ENDIF
  ENDIF

;==================  END Legend =================;

;
; BEFORE THIS POINT, USE DEVICE COORDINATE
ENDIF ELSE BEGIN
; AFTER THIS POINT, USE WINDOW COORDINATE(RAW)
;
  IF hv EQ 0 THEN BEGIN
        IF KEYWORD_SET(T1) THEN XYOUTS, X(0), Y(0) + stepy * 2, T1
        IF KEYWORD_SET(T2) THEN XYOUTS, X(0)+stepx*(numlev-1), Y(0)+stepy*2, T2
  ENDIF

  IF hv EQ 1 THEN BEGIN
        IF KEYWORD_SET(T1) THEN XYOUTS, X(0)+stepx*2, Y(0) + stepy/2, T1, ORIENTATION = 270
        IF KEYWORD_SET(T2) THEN XYOUTS, X(0)+stepx*2, Y(0)-stepy*numlev, T2, ORIENTATION = 270
  ENDIF

; contour bar tags
  IF KEYWORD_SET(LEV) THEN BEGIN
        UseTAG = 1
  ENDIF

  FOR k = 0, numlev - 1 DO BEGIN

    POLYFILL, X, Y, COLOR = k

    IF hv EQ 0 THEN BEGIN
        IF UseTAG EQ 1 THEN BEGIN
                IF UseString EQ 1 THEN XYOUTS, X(0), Y(0) - stepy, LEV(k)
                IF UseString EQ 0 THEN XYOUTS, X(0), Y(0) - stepy, strtrim(string(LEV(k),format=format),2)
;               IF UseString EQ 0 THEN XYOUTS, X(0), Y(0) - stepy, strtrim(string(LEV(k),format='(I5)'),2)
        ENDIF
        X = stepx + X ;horizontal
    ENDIF

    IF hv EQ 1 THEN BEGIN
        IF UseTAG EQ 1 THEN BEGIN
            IF UseString EQ 1 THEN XYOUTS, X(0)+stepx*1.1, Y(0)+stepy/2, LEV(k)
            IF UseString EQ 0 THEN BEGIN
                IF(LEV(k) GE 0.0) THEN BEGIN
                        outs = string(LEV(k))
                        outs = strtrim(outs)
                        outs = strtrim(outs,1)
                        zero_at = stregex(outs,'(0+)$', length=len)
                        IF(zero_at NE -1) THEN BEGIN
                           slen = strlen(outs)
                           outs = strmid(outs,0,slen-len)
                           IF(stregex(outs, '\.$', length=len) NE -1) THEN outs=outs+'0'
                        ENDIF
                        XYOUTS, X(0)+stepx*1.1, Y(0)+stepy/2, outs
                ENDIF ELSE BEGIN
                        outs = string(LEV(k))
                        minus_at = strpos(outs, '-')
                        XYOUTS, X(0)+stepx*1.1, Y(0)+stepy/2, strmid(outs, minus_at, 5)
                ENDELSE
            ENDIF
            Y = Y - stepy ;vertical
        ENDIF
    ENDIF

  ENDFOR

ENDELSE

RETURN
END

FUNCTION INTERPOL2D, P, X, Y, XI, YI, _EXTRA=_extra

  nX = N_ELEMENTS(X)
  nY = N_ELEMENTS(Y)

  ;* INTERPOLATE requires the original data be regularly gridded *;
  ;* The simplest way will be to transform the interpolated *;
  ;* coordinates onto regular grid [0,nX-1]x[0,nY-1] *;
  Xreg = INTERPOL(FINDGEN(nX),X,XI)
  Yreg = INTERPOL(FINDGEN(nY),Y,YI)

  Pnew = INTERPOLATE(P,Xreg,Yreg,/GRID, _EXTRA=_extra)

RETURN, Pnew
END

;------------------------------------------------------------------
;Procedure: InitHue
;------------------------------------------------------------------
; Initiate a Hue color scale
;
; Data should be stretched from
; byte 0 to byte 253 (rainbow)
;
; Background assigned
; byte 254 (white)
;
; Coastlines and Text assigned
; byte 255 (black)
;

PRO InitHue2

LUTR=BYTARR(256)
LUTG=BYTARR(256)
LUTB=BYTARR(256)

;;;;;;;;;;;;;;;;;;
; RED
;;;;;;;;;;;;;;;;;;

FOR INDEX = 0,50 DO BEGIN
 DYDX = 173.0 - ((173.0*INDEX)/50.0)
 LUTR(INDEX) = BYTE(DYDX)
ENDFOR
LUTR(51:113)=0
FOR I=114,145 DO BEGIN
 DX=FLOAT(I)-113.
 DYDX=(255.-0.)/(146.-113.)
 LUTR(I)=BYTE((DYDX*DX)+0.)
ENDFOR
LUTR(146:230)=255
FOR I=231,253 DO BEGIN
 DYDX=255.0 - 75.0*(I-231.0)/(22.0)
 LUTR(I)=BYTE((DYDX))
ENDFOR

;;;;;;;;;;;;;;;;;;
; GREEN
;;;;;;;;;;;;;;;;;;

LUTG(0:36)=0
FOR I=37,129 DO BEGIN
 DX=FLOAT(I)-36.
 DYDX=(255.-0.)/(130.-36.)
 LUTG(I)=BYTE((DYDX*DX)+0.)
ENDFOR
LUTG(130:154)=255
FOR I=155,250 DO BEGIN
 DX=FLOAT(I)-154.
 DYDX=(0.-255.)/(251.-154.)
 LUTG(I)=BYTE((DYDX*DX)+255.)
ENDFOR
LUTG(251:253)=0

;;;;;;;;;;;;;;;;;;
; BLUE
;;;;;;;;;;;;;;;;;;

FOR I=0,60 DO BEGIN
 DYDX = 255.0 - (85.0*(60-I)/60.0)
 LUTB(I)=BYTE(DYDX)
ENDFOR
LUTB(61)=255
FOR I=62,64 DO BEGIN
 DX=FLOAT(I)-61.
 DYDX=(238.-255.)/(65.-61.)
 LUTB(I)=BYTE((DYDX*DX)+255.)
ENDFOR
LUTB(65:77)=238
FOR I=78,124 DO BEGIN
 DX=FLOAT(I)-77.
 DYDX=(0.-238.)/(125.-77.)
 LUTB(I)=BYTE((DYDX*DX)+238.)
ENDFOR
LUTB(125:253)=0

;;;;;;;;;;;;;;;;;;
; WHITE
;;;;;;;;;;;;;;;;;;
;reserve 254 (white) - background
LUTR(254)=255
LUTG(254)=255
LUTB(254)=255

;;;;;;;;;;;;;;;;;;
; BLACK
;;;;;;;;;;;;;;;;;;
;reserve 255 (black) - text and coastlines
LUTR(255)=0
LUTG(255)=0
LUTB(255)=0

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
; LOAD NEW COLOR TABLE
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
TVLCT, LUTR, LUTG, LUTB

RETURN
END


;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
; This produces a white background image rather than black ground
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
; Version 1.1     Oct. 28 2004
;
; A new defintion of White-Black Linear Color table,
; which is the reverse of the Black-White Linear color table
;
; Data should be stretched from
; byte 0 to byte 253 (white-black linear)
;
; background assigned
; byte 254 (white)
;
; Coastlines and Text assigned
; byte 255 (black)
;
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
pro white_black

LUTR=BYTARR(256)
LUTG=BYTARR(256)
LUTB=BYTARR(256)

loadct,0,/SILENT ;Black-White linear color table

TVLCT, LUTR, LUTG, LUTB, /get

LUTR=reverse(LUTR)
LUTG=reverse(LUTG)
LUTB=reverse(LUTB)

;;;;;;;;;;;;;;;;;;
; WHITE
;;;;;;;;;;;;;;;;;;
;reserve 254 (white) - background
LUTR(254)=255
LUTG(254)=255
LUTB(254)=255

;;;;;;;;;;;;;;;;;;
; BLACK
;;;;;;;;;;;;;;;;;;
;reserve 255 (black) - text and coastlines
LUTR(255)=0
LUTG(255)=0
LUTB(255)=0

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
; LOAD NEW COLOR TABLE
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
TVLCT,LUTR,LUTG,LUTB

RETURN
END

;* Same function as linspace in Matlab *;
FUNCTION LINSPACE, x0,x1,N

IF N GT 1 THEN BEGIN
  dx = (x1 - x0)/FLOAT(N - 1)
  ret = FLTARR(N)
  FOR k = 0, N - 1 DO BEGIN
    ret[k] = x0 + k*dx
  ENDFOR
ENDIF ELSE ret = x0

RETURN, ret
END


;* BWHUE adjusted
PRO InitBWHUE
;* Black -> White -> Hue color table *;
;* Black White
H1 = REPLICATE(0.,128)
S1 = REPLICATE(0.,128)
V1 = LINSPACE(0.,0.8,128)
;* Hue
;H2 = REVERSE(LINSPACE(180,540,125) MOD 360)
;H2 = REVERSE(LINSPACE(300,600,125) MOD 360)
blue  = 240
green = 120
red   = 0
hf    = 1.7
H21 = blue-(blue-green)*(SINH(LINSPACE(0,hf,61))/SINH(hf)*61./62.)
H22 = red -(red -green)*(SINH(LINSPACE(hf,0,62))/SINH(hf))
H2 = [H21,H22]
S2 = LINSPACE(0.6,0.8,123)
V2 = REPLICATE(1.,123)
H = [H1,0.0,H2,blue,red,0.0,0.]
S = [S1,0.0,S2,1.0 ,1.0,1.0,0.]
V = [V1,1.0,V2,0.6 ,0.6,0.4,0.]
TVLCT, H, S, V, /HSV
RETURN
END


PRO InitRBWHUE
;* Reversed Black -> White -> Hue color table *;
;* Black White
H1 = REPLICATE(0.,123)
S1 = REPLICATE(0.,123)
V1 = LINSPACE(0.,0.8,123)
;* Hue
;H2 = REVERSE(LINSPACE(180,540,125) MOD 360)
;H2 = REVERSE(LINSPACE(300,600,125) MOD 360)
blue  = 240
green = 120
red   = 0
hf    = 1.7
H21 = blue-(blue-green)*(SINH(LINSPACE(0,hf,64))/SINH(hf)*64./64.)
H22 = red -(red -green)*(SINH(LINSPACE(hf,0,64))/SINH(hf))
H2 = [H21,H22]
S2 = LINSPACE(0.6,0.8,128)
V2 = REPLICATE(1.,128)
H = [REVERSE(H2),0.0,REVERSE(H1),blue,red,0.0,0.]
S = [REVERSE(S2),0.0,REVERSE(S1),1.0 ,1.0,1.0,0.]
V = [REVERSE(V2),1.0,REVERSE(V1),0.6 ,0.6,0.4,0.]
TVLCT, H, S, V, /HSV
RETURN
END


PRO BWPaleHUE
;* Black -> White -> Pale Blue -> Deep Red color table *;
;* Black White
H1 = REPLICATE(0.,128)
S1 = REPLICATE(0.,128)
V1 = LINSPACE(0.,0.8,128)
;* Hue
;H2 = REVERSE(LINSPACE(180,540,125) MOD 360)
;H2 = REVERSE(LINSPACE(300,600,125) MOD 360)
blue  = 240
green = 120
red   = 0
hf    = 1.7
H21 = blue-(blue-green)*(SINH(LINSPACE(0,hf,61))/SINH(hf)*61./62.)
H22 = red -(red -green)*(SINH(LINSPACE(hf,0,62))/SINH(hf))
H2 = [H21,H22]
; saturations
smin=.10  &  smax=.8  &  sf=2.5
S2 = smax-(smax-smin)*SINH(LINSPACE(sf,0,123))/SINH(sf)
V2 = REPLICATE(1.,123)
H = [H1,0.0,H2,blue,red,0.0,0.]
S = [S1,0.0,S2,1.0 ,1.0,1.0,0.]
V = [V1,1.0,V2,0.6 ,0.6,0.4,0.]
TVLCT, H, S, V, /HSV
RETURN
END

;* RBWHUE2
;* Reversed Black -> White -> Hue color table *;
PRO InitR2BWHUE
;* Black White
H1 = REPLICATE(0.,123)
S1 = REPLICATE(0.,123)
V1 = LINSPACE(0.3,0.9,123)
;* Hue
H2 = REVERSE(LINSPACE(240,540,128) MOD 360)
;H2 = REVERSE(LINSPACE(300,600,128) MOD 360)
S2 = REPLICATE(1.,128)
V2 = REPLICATE(1.,128)
H = [REVERSE(H2),0.0,REVERSE(H1),0,0,0.0,0.]
S = [REVERSE(S2),0.0,REVERSE(S1),0,0,1.0,0.]
V = [REVERSE(V2),1.0,REVERSE(V1),1,0,0.4,0.]
TVLCT, H, S, V, /HSV
RETURN
END

;* EVEHUE
;* Black -> White -> Hue color table used by EVE model *;
PRO InitEVEHUE
;* Black White
H1 = REPLICATE(0.,128)
S1 = REPLICATE(0.,128)
V1 = LINSPACE(0.,0.8,128)
;* Hue
H2 = LINSPACE(270.,0.,123)
S2 = LINSPACE(0.5,1.0,123)
V2 = REPLICATE(1.,123)
H = [H1,0.0,H2,270.,0.0,0.0,0.]
S = [S1,0.0,S2,0.50,1.0,1.0,0.]
V = [V1,1.0,V2,0.60,0.6,0.4,0.]
TVLCT, H, S, V, /HSV
RETURN
END

;* REVEHUE
;* Reversed Black -> White -> Hue color table used by EVE model *;
PRO InitREVEHUE
;* Black White
H1 = REPLICATE(0.,123)
S1 = REPLICATE(0.,123)
V1 = LINSPACE(0.,0.8,123)
;* Hue
H2 = LINSPACE(270.,0.,128)
S2 = LINSPACE(0.5,1.0,128)
V2 = REPLICATE(1.,128)
H = [REVERSE(H2),0.0,REVERSE(H1),270.,0.0,0.0,0.]
S = [REVERSE(S2),0.0,REVERSE(S1),0.50,1.0,1.0,0.]
V = [REVERSE(V2),1.0,REVERSE(V1),0.60,0.6,0.4,0.]
TVLCT, H, S, V, /HSV
RETURN
END

;* Reversed BWHUE
;* Hue -> white -> black color table *;
PRO InitR3BWHUE
;* Black White
H2 = REPLICATE(0.,125)
S2 = REPLICATE(0.,125)
V2 = LINSPACE(0.4,1.,125)
;* Hue
H1 = REVERSE(LINSPACE(220,540,128) MOD 360)
S1 = REPLICATE(1.,128)
V1 = REPLICATE(1.,128)
H = [H1,0.0,H2,0.0,0.]
S = [S1,0.0,S2,1.0,0.]
V = [V1,1.0,V2,0.4,0.]
TVLCT, H, S, V, /HSV
RETURN
END

;* BWHUE
;* Black -> Pink -> Hue color table *;
PRO InitHUE
;* Black Pink
huemax = 300.
H1 = REPLICATE(huemax,128)
sf = 8.
smin = 0.3
smax = 0.5
S1 = smax - (smax-smin)*SINH(LINSPACE(0.,sf,128))/SINH(sf)
vf = 1.
vmin = 0.
V1 = [1. - (1.-vmin)*ABS(SINH(LINSPACE(-vf,0, 128))/SINH(vf))]

;* Hue
huemax = 240.
H2 = LINSPACE(huemax,0,123)
sf = 0.0001
smin = 1.0 ;0.3
smax = 1.0
S2 = smax - (smax-smin)*SINH(LINSPACE(sf,0.,123))/SINH(sf)
V2 = REPLICATE(1.,123)


H = [H1,0.0,H2,huemax,0.  ,0.0,0.]
S = [S1,0.0,S2,smax,  smax,0.0,0.]
V = [V1,1.0,V2,0.6,   0.6, 0.5,0.]

TVLCT, H, S, V, /HSV
RETURN
END


PRO InitBlueOrange

  M1 = 128
  M2 = 123

  ;% hues
  red      = 15. ;0.
  yellow   = 60. ;1./6.*360
  cyan     = 180. ;3./6.*360
  blue     = 225. ;4./6.*360
  H = [LINSPACE(blue,cyan,M1), $   ;  0-127: Blue - Cyan
       0.,$                        ;    128: White
       LINSPACE(yellow,red,M2),$   ;129-251: Yellow - Red
;       blue, $                     ;    252: Dark Blue
       300, $                      ;    252: Purple
;       red,  $                     ;    253: Dark Red
       320,$                       ;    253: Cerise
       0.,$                        ;    254: Grey
       0.]                         ;    255: Black

  ; saturations
  smin     = .4
;  smin     = .3
  smax     = .95
  sf       = 2.5
  S = [smax - (smax-smin)*SINH(LINSPACE(0,sf,M1))/SINH(sf), $
       0., $
       smax - (smax-smin)*SINH(LINSPACE(sf,0,M2))/SINH(sf), $
       1., $
       .78, $
       0., $
       0.]

  ; values
  vmin     = .6
  vmax     = 0.95
  vf       = 1.4
  V = [vmax - (vmax-vmin)*ABS(SINH(LINSPACE(-vf,0, M1))/SINH(vf)), $
       1., $
       vmax - (vmax-vmin)*ABS(SINH(LINSPACE(0, vf, M2))/SINH(vf)), $
       0.5, $
       .87, $
       0.5,  $
       0]

TVLCT, H, S, V, /HSV

RETURN
END

;COLDWARM
;  Blue -> Red  color table
;Colormap with half cold and half warm colors.
;H,S,V = Hue, Saturation, Value
;C,W = Cold and Warm parts
PRO InitCOLDWARM

  M1 = 128
  M2 = 123

  ;% hues
  red      = 0.
  blue     = 4./6.*360
  H = [LINSPACE(blue,blue,M1), $   ;  0-127: Blue - Cyan
       0.,$                        ;    128: White
       LINSPACE(red,red,M2),$      ;129-251: Yellow - Red
;        blue,$                      ;    252: Dark Blue
;        red,$                       ;    253: Dark Red
       300,$                       ;    252: Dark Blue
       320,$                       ;    253: Dark Red
       0.,$                        ;    254: Grey
       0.]                         ;    255: Black

  ; saturations
  smin     = .3
  smax     = 1.
  sf       = 2.
  S = [smax - (smax-smin)*SINH(LINSPACE(0,sf,M1))/SINH(sf), $
       0., $
       smax - (smax-smin)*SINH(LINSPACE(sf,0,M2))/SINH(sf), $
;        1., $
;        1., $
       1., $
       .78, $
       0., $
       0.]

  ; values
  vmin     = .5
  vf       = 2.
  V = [1. - (1.-vmin)*ABS(SINH(LINSPACE(-vf,0, M1))/SINH(vf)), $
       1., $
       1. - (1.-vmin)*ABS(SINH(LINSPACE(0, vf, M2))/SINH(vf)), $
;        0.6*vmin, $
;        0.6*vmin, $
       0.5, $
       0.87, $
       0.5,  $
       0]

TVLCT, H, S, V, /HSV

RETURN
END

;COLDWARM
;  Blue -> Red  color table
;Colormap with half cold and half warm colors.
;H,S,V = Hue, Saturation, Value
;C,W = Cold and Warm parts
PRO GreenBrown

  M1 = 128
  M2 = 123

  ;% hues
  brown     = 30.
  green     = 90.
  H = [LINSPACE(brown,brown,M1), $ ;  0-127: Dark Brown - Light Brown
       0.,$                        ;    128: White
       LINSPACE(green,green,M2),$  ;129-251: Dark Green - Light Green
       brown,$                     ;    252: Dark Brown
       green,$                     ;    253: Dark Green
       0.,$                        ;    254: Grey
       0.]                         ;    255: Black

  ; saturations
  smin     = .4
  smax     = 1.
  sf       = 3.
  S = [smax - (smax-smin)*SINH(LINSPACE(0,sf,M1))/SINH(sf), $
       0., $
       smax - (smax-smin)*SINH(LINSPACE(sf,0,M2))/SINH(sf), $
       smax, $
       smax, $
       0., $
       0.]

  ; values
  vmin     = .5
  vf       = 1.
  V = [1. - (1.-vmin)*ABS(SINH(LINSPACE(-vf,0, M1))/SINH(vf)), $
       1., $
       1. - (1.-vmin)*ABS(SINH(LINSPACE(0, vf, M2))/SINH(vf)), $
       0.6*vmin, $
       0.6*vmin, $
       0.5,  $
       0]

TVLCT, H, S, V, /HSV

RETURN
END

PRO PinkGreen

  M1 = 128
  M2 = 123

  ;% hues
  green     = 120.
  pink      = 300.
  H = [LINSPACE(pink,pink,M1),   $ ;  0-127: Dark Pink - Light Pink
       0.,$                        ;    128: White
       LINSPACE(green,green,M2),$  ;129-251: Dark Green - Light Green
       pink,                    $  ;    252: Dark Pink
       green,                   $  ;    253: Dark Green
       0.,$                        ;    254: Grey
       0.]                         ;    255: Black

  ; saturations
  smin     = .2
  smax     = 1.
  sf       = 2.
  S = [smax - (smax-smin)*SINH(LINSPACE(0,sf,M1))/SINH(sf), $
       0., $
       smax - (smax-smin)*SINH(LINSPACE(sf,0,M2))/SINH(sf), $
       smax, $
       smax, $
       0., $
       0.]

  ; values
  vmin     = .35
  vf       = 1.
  V = [1. - (1.-vmin)*ABS(SINH(LINSPACE(-vf,0, M1))/SINH(vf)), $
       1., $
       1. - (1.-vmin)*ABS(SINH(LINSPACE(0, vf, M2))/SINH(vf)), $
       0.6*vmin, $
       0.6*vmin, $
       0.5,  $
       0]

TVLCT, H, S, V, /HSV

RETURN
END

PRO RPinkGreen

  M1 = 128
  M2 = 123

  ;% hues
  green     = 120.
  pink      = 300.
  H = [LINSPACE(green,green,M1),   $ ;  0-127: Dark Green - Light Green
       0.,$                          ;    128: White
       LINSPACE(pink,pink,M2),$      ;129-251: Dark Pink - Light Pink
       green,$                       ;  252: Dark Green
       pink,$                        ;  253: Dark Pink
       0.,$                        ;    254: Grey
       0.]                         ;    255: Black

  ; saturations
  smin     = .2
  smax     = 1.
  sf       = 2.
  S = [smax - (smax-smin)*SINH(LINSPACE(0,sf,M1))/SINH(sf), $
       0., $
       smax - (smax-smin)*SINH(LINSPACE(sf,0,M2))/SINH(sf), $
       smax, $
       smax, $
       0., $
       0.]

  ; values
  vmin     = .35
  vf       = 1.
  V = [1. - (1.-vmin)*ABS(SINH(LINSPACE(-vf,0, M1))/SINH(vf)), $
       1., $
       1. - (1.-vmin)*ABS(SINH(LINSPACE(0, vf, M2))/SINH(vf)), $
       0.6*vmin, $
       0.6*vmin, $
       0.5,  $
       0]

TVLCT, H, S, V, /HSV

RETURN
END


PRO StepSeq3

  M1 = 128
  M2 = 123

  pink = 300.
  H1 = LINSPACE(pink,pink,M1)

  smin     = .3
  smax     = .9
  sf       = 2.
  S1 = smax - (smax-smin)*SINH(LINSPACE(0,sf,M1))/SINH(sf)

  vmax     = 1.
  vmin1    = 0.4
  vmin2    = 0.5
  vf       = 1.
  V1 = vmax - (vmax-vmin1)*ABS(SINH(LINSPACE(-vf,0, M1))/SINH(vf))

  color = [40.,120.,190.]
  ncolor = N_ELEMENTS(color)
  Ns = CEIL(FLOAT(M2)/ncolor)
  H2 = (REFORM(REBIN(TRANSPOSE(color),Ns,ncolor),Ns*ncolor))[0:M2-1]
  S2 = smax - (smax-smin)*SINH(LINSPACE(sf,0,Ns))/SINH(sf)
  S2 = (REFORM(TRANSPOSE(REBIN(TRANSPOSE(S2),ncolor,Ns)),ncolor*Ns))[0:M2-1]
  V2 = vmax - (vmax-vmin2)*ABS(SINH(LINSPACE(0, vf, Ns))/SINH(vf))
  V2 = (REFORM(TRANSPOSE(REBIN(TRANSPOSE(V2),ncolor,Ns)),ncolor*Ns))[0:M2-1]

  H = [H1,0,H2,pink,color[ncolor-1],0,0]
  S = [S1,0,S2,smax,smax,0,0]
  V = [V1,1,V2,0.6*vmin1,0.6*vmin2,0.5,0]

TVLCT, H, S, V, /HSV

RETURN
END


;* Define the ticks on the bar *;
FUNCTION BarTicks, lvls, minval, maxval, BFORMAT=bformat, BTICKS=nticks
  IF N_ELEMENTS(nticks) EQ 0 THEN nticks = 3

  vorder = FLOOR(ALOG10(MAX([ABS(minval),ABS(maxval)])))

  rng = FLOAT(maxval)-FLOAT(minval)
  rorder = FLOOR(ALOG10(rng))

  intv = rng/nticks
  iorder = FLOOR(ALOG10(intv))
  intv = FLOOR(FLOAT(intv)/10.^iorder)*10.^iorder

  ;* The starting tick *;
  IF FLOAT(minval)*FLOAT(maxval) LE 0 THEN tickv = 0. ELSE $
    tickv = ROUND(0.5*(FLOAT(minval)+FLOAT(maxval))/10.^rorder)*10.^rorder

  ;* Other ticks *;
  WHILE MAX(tickv) + intv LE maxval DO BEGIN
    tickv = [tickv, MAX(tickv) + intv]
  ENDWHILE
  WHILE MIN(tickv) - intv GE minval DO BEGIN
    tickv = [MIN(tickv) - intv, tickv]
  ENDWHILE

  if N_ELEMENTS(bformat) ne 0 then begin
    tickn = STRING(tickv,FORMAT=bformat)
  endif else begin
    IF ABS(vorder) LE 2 THEN BEGIN
      if iorder ge 0 then form = '(I)' else begin
         numdec = STRTRIM(STRING(ABS(iorder),FORMAT='(I)'),2)
         numint = vorder GE 0 ? $
                    STRTRIM(STRING(ABS(iorder)+vorder+3,FORMAT='(I)'),2) : $
                    STRTRIM(STRING(ABS(iorder)+3,FORMAT='(I)'),2)
         form = '(F' + numint + '.' + numdec + ')'
      endelse
      tickn = STRING(tickv,FORMAT=form)
    ENDIF ELSE BEGIN
      tickn = STRING(FLOAT(tickv)/10.^vorder,FORMAT='(F5.2)')+$
              STRING("327B) + '10!U' + $  ;"
              STRTRIM(STRING(vorder,FORMAT='(I)'),2) + '!N'
    ENDELSE
  endelse

  btickname = STRARR(N_ELEMENTS(lvls))
  FOR j = 0, N_ELEMENTS(tickn)-1 DO BEGIN
    dummy = MIN(ABS(lvls-tickv[j]),k)
    btickname[k] = STRTRIM(tickn[j],2)
  ENDFOR

RETURN, btickname
END


;-----------------------------------------------------------;
;Procedure: PlotContour
;-----------------------------------------------------------;
;Description: Standard procedure to plot contours.  Default
;             color function is InitHue.  Vertical bars are
;             provided by default.
;Arguments:   data - data[x,y], a 2D array of data points
;             x, y - independent variables of data[x,y]
;             NLVLS - number of contour levels, default = 20
;             XYTITLE, XYRANGE, CHARSIZE - same as in PLOT
;             CELL_FILL - if cell_fill = 1, it is filled
;                   colored; otherwise, contour lines
;                   will be used
;             FOLLOW - set contour values on the contour
;                      lines
;             BFORMAT, BTITLE, BCHARIZE - field variables
;                   for the contour bar.
;                   FORMAT = numerical format along the bar,
;                   TITLE = title of the bar
;                   CHARSIZE = charsize along the bar
;             _EXTRA - passes all other keywords options to
;                      CONTOUR.  e.g. POSITION

PRO PlotContour, data, x, y, $
                 NLVLS = nlvls, CLEVELS = clvls, CRATIOS = cratios, $
                 MAXLVL = maxval, MINLVL = minval,  $
                 XTITLE = xtitle, YTITLE = ytitle, $
                 XSTYLE = xstyle, YSTYLE = ystyle, $
                 XRANGE = xrange, YRANGE = yrange,  $
                 NOFILL = nofill, $
                 CELL_FILL = cell_fill, $
                 C_COLORS = col_v, $
                 C_LINESTYLE = c_linestyle, $
                 NOFOLLOW = nofollow, $
                 HUE = hue, BWHUE = bwhue, RBWHUE = rbwhue, $
                 EVEHUE=evehue, R2BWHUE = r2bwhue, $
                 COLOR_SCHEME = color_scheme, $
                 DARKEDGE = darkedge, $
                 NOZERO = nozero, $
                 CHARSIZE = charsize, $
                 BCONTINUOUS = bcontinuous, $
                 BFORMAT = bformat, BTITLE = btitle, $
                 BCHARSIZE = bcharsize, $
                 BTICKNAME = btickname, $
                 BARROWEND = barrowend, $
                 BPOSITION = bpos, $
                 BWIDTH = bwidth, $
                 NOBAR = nobar, $
                 BHORIZONTAL = bhoriz, $
                 NAN = nan, COLOR_NAN=color_nan,$
                 BLOCK = block, $
                 BLOG = blog, BEXP = bexp, $
                 RESAMPLE = resample, $
                 _EXTRA = _extra

IF SIZE(data,/TYPE) EQ 0 OR SIZE(data,/TYPE) GT 5 THEN $
  MESSAGE, 'DATA must be real'

dim = SIZE(data,/DIM)
dummy = WHERE(dim GT 1, n_dim)
;IF n_dim NE 2 THEN MESSAGE, 'DATA must be 2-D'
IF N_ELEMENTS(dim) GT 2 THEN MESSAGE, /INFO, 'DATA needs to be REFORM-ed'

;* Not-a-Number
IF N_ELEMENTS(nan) EQ 0 THEN nan = !VALUES.F_NAN
;* Check *;
index = WHERE(data NE nan AND ~FINITE(data,/NAN), count1, NCOMPLEMENT=cnan1)
IF count1 EQ 0 THEN BEGIN
  PRINT, '  %% PlotContour: All values are NaN'
  RETURN
ENDIF
IF cnan1 GT 0 AND ~KEYWORD_SET(CELL_FILL) THEN BEGIN
  ;PRINT, '  %% PlotContour: NAN exists ... setting /CELL_FILL'
  CELL_FILL = 1
ENDIF

;* Max and Min values of contour levels *;
IF N_ELEMENTS(maxval) EQ 0 THEN maxval=MAX(data[index],/NAN)
IF N_ELEMENTS(minval) EQ 0 THEN minval=MIN(data[index],/NAN)
IF N_ELEMENTS(cratios) NE 0 AND N_ELEMENTS(clvls) NE 0 THEN $
   MESSAGE, 'ONLY CLEVELS OR CRATIOS CAN BE SPECIFIED'
IF N_ELEMENTS(cratios) NE 0 THEN BEGIN
  clvls = MAX(ABS([maxval,minval]))*cratios
ENDIF
;* IF clvls is supplied, then override the previous settings *;
IF N_ELEMENTS(clvls) NE 0 THEN BEGIN
  maxval = MAX(clvls,/NAN)
  minval = MIN(clvls,/NAN)
ENDIF
IF maxval EQ minval THEN BEGIN
  PRINT, "  %% PlotContour: Max. and min. of contour levels equal. " $
         + "Unable to process ... "
  RETURN
ENDIF

;* Number of contour levels *;
IF N_ELEMENTS(nlvls) EQ 0 AND N_ELEMENTS(clvls) EQ 0 THEN BEGIN
  nlvls = KEYWORD_SET(BCONTINUOUS) ? 20 : 20
ENDIF ELSE BEGIN
  IF N_ELEMENTS(clvls) NE 0 THEN BEGIN
     nlvls = N_ELEMENTS(clvls)-1
  ENDIF
ENDELSE

;* Contour levels *;
IF N_ELEMENTS(clvls) EQ 0 THEN BEGIN
  valrng = maxval - minval
  rlevl  = valrng/float(nlvls)
;  lvls = findgen(nlvls+1)*rlevl + minval
  lvls = findgen(nlvls)*rlevl + minval
  clvls = findgen(nlvls+1)*rlevl + minval
ENDIF ELSE BEGIN
  ;* Reserve user-supplied clvls *;
  lvls = clvls
  maxval = MAX(lvls)
  minval = MIN(lvls)
  lvls = clvls[0:nlvls-1]
ENDELSE

;* Titles *;
IF N_ELEMENTS(xtitle) EQ 0 THEN xtitle = ''
IF N_ELEMENTS(ytitle) EQ 0 THEN ytitle = ''

;* Axis styles *;
IF N_ELEMENTS(xstyle) EQ 0 THEN xstyle = 1
IF N_ELEMENTS(ystyle) EQ 0 THEN ystyle = 1

;* Ranges *;
IF N_ELEMENTS(xrange) LE 1 THEN xrange = [MIN(x,/NAN), MAX(x,/NAN)]
IF N_ELEMENTS(yrange) LE 1 THEN yrange = [MIN(y,/NAN), MAX(y,/NAN)]

;* FILL, CELL_FILL, FOLLOW *;
IF KEYWORD_SET(NOFILL) THEN BEGIN
  fill = 0
  cell_fill = 0
ENDIF ELSE BEGIN
  IF KEYWORD_SET(cell_fill) THEN BEGIN
    fill = 0
    cell_fill = 1
  ENDIF ELSE BEGIN
    fill = 1
    cell_fill = 0
  ENDELSE
ENDELSE

IF KEYWORD_SET(nofollow) THEN follow = 0 ELSE follow = 1

IF N_ELEMENTS(c_linestyle) EQ 0 THEN c_linestyle = (lvls LT 0.0)
CASE N_ELEMENTS(color_nan) OF
  0:    BEGIN
          IF KEYWORD_SET(BARROWEND) THEN $
            color_nan = [252,253] $
          ELSE color_nan = [254,254]
        END
  1:    color_nan = REPLICATE(color_nan,2)
  ELSE:
ENDCASE

;* POSITION and CHARSIZE *;
;IF N_ELEMENTS(position) EQ 0 THEN position =
IF N_ELEMENTS(charsize) EQ 0 THEN charsize = !P.CHARSIZE

;* Bar Title and Numerical Format *;
IF N_ELEMENTS(btitle) EQ 0 THEN btitle = ''
IF N_ELEMENTS(bformat) EQ 0 THEN bformat = '(G10.2)'
IF N_ELEMENTS(bcharsize) EQ 0 THEN bcharsize = 1.

IF N_ELEMENTS(bpos) EQ 0 THEN bpos = [0.,0.]
IF N_ELEMENTS(bwidth) EQ 0 THEN bwidth = [1,1]
IF KEYWORD_SET(bhoriz) EQ 0 THEN bvert = 1 ELSE bvert = 0

;* Default setting of plotting parameters *;
IF N_ELEMENTS(col_v) EQ 0 THEN BEGIN
  if keyword_set(NOZERO) then begin
      col_v = ROUND(LINSPACE(129.,252.,nlvls))
      col_v_edge = INTARR(nlvls)+255 ;* Darkened Edges *;
  endif else begin
    col_v = INTARR(nlvls)
    col_v_edge = INTARR(nlvls) ;* Darkened Edges *;
    ;* Make the zero level white *;
    ind = WHERE(DOUBLE(clvls[0:nlvls-1])*clvls[1:nlvls] LE 0, c0)
    IF c0 GT 0 THEN BEGIN
      IF c0 LE 2 THEN BEGIN
        col_v[ind] = 128
      ENDIF ELSE BEGIN
        MESSAGE, 'Contour Levels are not arranged monotonically'
      ENDELSE
    ENDIF

    ;* Make negative values blue *;
    ind = WHERE(lvls LT 0, count)
    expm = 3 ;* chosen such that when log (exp) scale are preferred, the
               ;* 2/3 (1/3) is mapped to 1/3 (2/3)
    IF count-c0 GE 1 THEN BEGIN
      CASE (1) OF
        KEYWORD_SET(BEXP): $
          col_v[ind[0:count-1-(c0 GT 0)]] = ROUND($
            127*REVERSE(1-(EXP(LINSPACE(0.,expm,count-(c0 GT 0)))-1)/(EXP(expm)-1)))
        KEYWORD_SET(BLOG): $
           col_v[ind[0:count-1-(c0 GT 0)]] = ROUND($
             127*REVERSE(1-ALOG(LINSPACE(1.,EXP(expm),count-(c0 GT 0)))/expm))
        ELSE: col_v[ind[0:count-1-(c0 GT 0)]] = ROUND(LINSPACE(0.,127.,count-(c0 GT 0)))
      ENDCASE
      col_v_edge[ind] = col_v[ind-2]
      IF count-c0 GT 2 THEN col_v_edge[0:1] = 253
      IF count-c0 EQ 2 THEN col_v_edge[0] = 253
      IF count-c0 EQ 1 THEN col_v_edge[0] = 0
    ENDIF

    ;* Make positive values red *;
    ind = WHERE(lvls GT 0, count)
    IF count GE 1 THEN BEGIN
      CASE (1) OF
        KEYWORD_SET(BEXP): $
           col_v[ind] = ROUND($
             129+122*((EXP(LINSPACE(0.,expm,count))-1)/(EXP(expm)-1)))
        KEYWORD_SET(BLOG): $
           col_v[ind] = ROUND($
             129+122*ALOG(LINSPACE(1.,EXP(expm),count))/expm)
        ELSE: col_v[ind] = ROUND(LINSPACE(129.,251.,count))
      ENDCASE
      col_v_edge[ind] = col_v[ind+1]
      IF count GE 2 THEN col_v_edge[nlvls-1] = 252
      IF count EQ 1 THEN col_v_edge[nlvls-1] = 251
    ENDIF
  endelse
ENDIF

;* Define out of range levels *;
lvls = [-9E29,lvls,maxval]
col_v = [color_nan[0],col_v,color_nan[1]]
IF N_ELEMENTS(col_v_edge) NE 0 THEN $
  col_v_edge = [255, col_v_edge, 255]

;* Save the old color *;
TVLCT, R0, G0, B0, /GET

;* Default color is InitColdWarm *;
IF N_ELEMENTS(color_scheme) NE 0 THEN BEGIN
  IF SIZE(color_scheme,/TYPE) EQ 2 THEN $
    LOADCT, color_scheme, /SILENT  $
  ELSE $
    CALL_PROCEDURE, color_scheme
ENDIF ELSE BEGIN
  IF KEYWORD_SET(HUE) THEN $
    InitHue $
  ELSE $
    IF KEYWORD_SET(BWHUE) THEN $
      InitBWHUE $
    ELSE $
      IF KEYWORD_SET(RBWHUE) THEN $
        InitRBWHUE $
      ELSE $
        IF KEYWORD_SET(EVEHUE) THEN $
          InitEVEHUE $
        ELSE $
          IF KEYWORD_SET(R2BWHUE) THEN $
            InitR2BWHUE $
          ELSE $
            InitColdWarm
ENDELSE

IF N_ELEMENTS(resample) NE 0 THEN BEGIN
 IF resample GT 1 THEN BEGIN
  data_ = data
  x_    = x      &     nx    = N_ELEMENTS(x)
  y_    = y      &     ny    = N_ELEMENTS(y)
  x = INTERPOL(x_,FINDGEN(nx),FINDGEN(resample*(nx-1)+1)/FLOAT(resample*(nx-1))*(nx-1))
  y = INTERPOL(y_,FINDGEN(ny),FINDGEN(resample*(ny-1)+1)/FLOAT(resample*(ny-1))*(ny-1))
  data  = Interpol2d(data_,x_,y_,x,y,/grid,cubic=-0.5,MISSING=nan)
 ENDIF
ENDIF

IF KEYWORD_SET(BLOCK) THEN BEGIN
  ;* Make the block contour *;
  BLKCONTOUR, data, x, y,    $
              LEVELS = lvls, $
              C_COLORS = col_v, $
              _EXTRA = _extra,$
              YTITLE = ytitle, XTITLE = xtitle, $
              XRANGE = xrange, YSTYLE = ystyle, $
              YRANGE = yrange, XSTYLE = xstyle
ENDIF ELSE BEGIN
  ;* Make the contour *;
  CONTOUR, data, x, y, $
         YTITLE = ytitle, XTITLE = xtitle, $
         XRANGE = xrange, YSTYLE = ystyle, $
         YRANGE = yrange, XSTYLE = xstyle, $
         FILL = fill, $
         CELL_FILL = cell_fill, LEVELS = lvls, $
         FOLLOW = follow, C_COLORS = col_v, $
         CHARSIZE = charsize, $
         c_linestyle= c_linestyle, $
         COLOR = 255, $
         _EXTRA = _extra;, TICKLEN = -1.*!P.TICKLEN

  ;* Edge Darkening *;
  IF KEYWORD_SET(DARKEDGE) AND (fill OR cell_fill) THEN BEGIN
    CONTOUR, data, x, y, $
           XRANGE = xrange, YSTYLE=ystyle+4, $ ;YSTYLE = 5, $
           YRANGE = yrange, XSTYLE=xstyle+4, $ ;XSTYLE = 5, $
           LEVELS = lvls, FOLLOW = 0,   $
           C_COLORS = col_v_edge, $
           /OVERPLOT, THICK = 0.5*!P.THICK
  ENDIF
ENDELSE

;* Make the vertical contour bar *;
IF bvert THEN BEGIN
  px = !x.window*!d.x_vsize
  py = !y.window*!d.y_vsize
  sx = px[1] - px[0] + 1  ;* +1 is to prevent zeros, meaningless
  sy = py[1] - py[0] + 1
  stepx=0.05*sx*bwidth[0]
  stepy=sy*0.8/nlvls*bwidth[1]
  xs=px(1)+0.05*sx*(bpos[0]+1.)
  ys=py(0)+sy*0.1*(bpos[1]+1.)
ENDIF ELSE BEGIN
  px = !x.window*!d.x_vsize
  py = !y.window*!d.y_vsize
  sx = px[1] - px[0] + 1  ;* +1 is to prevent zeros, meaningless
  sy = py[1] - py[0] + 1
  stepy=0.05*sy*bwidth[1]
  stepx=bwidth[0]*sx*0.8/nlvls
  ys=py[0] - 4.2*!D.Y_CH_SIZE - 0.05*(1.+bwidth[1])*sy*(1.-bpos[1])
  xs=px(0)+sx*0.1*(bpos[0]+1.)
ENDELSE

;IF N_ELEMENTS(clvls) NE 0 THEN BEGIN
  IF KEYWORD_SET(BTICKNAME) THEN BEGIN
    if N_ELEMENTS(BTICKNAME) NE nlvls+1 then begin
      PRINT, '  %% PlotContour: CLEVEL and BTICKNAME have different number of elements'
      STOP
    endif
    lev = btickname
    ISSTRING = 1
  ENDIF ELSE BEGIN
    IF KEYWORD_SET(BCONTINUOUS) THEN $
       lev = BarTicks(lvls[1:nlvls+1], minval, maxval, $
                      BFORMAT=bformat, _EXTRA=_extra) $
    ELSE $
      lev = STRING(lvls[1:nlvls+1],FORMAT=bformat)
    ISSTRING = 1
  ENDELSE
;ENDIF ELSE BEGIN
;  lev = lvls[1:nlvls+1]
;  ISSTRING = 0
;ENDELSE

IF NOT KEYWORD_SET(NOBAR) THEN BEGIN
  ContourBar, xs, ys, stepx, stepy, $
              LEV = lev, ISSTRING = isstring, $
              COL_V = col_v[1:nlvls], $
              COL_NAN = [col_v[0],col_v[nlvls+1]],$
              VERT = bvert, /border, istep = 2, /device, $
              BFORMAT = bformat, BTITLE = btitle, $
              BCHARSIZE = bcharsize, $
              BARROWEND = barrowend, $
              _EXTRA = _extra
ENDIF

;* Restore the old color *;
TVLCT, R0, G0, B0

IF N_ELEMENTS(resample) NE 0 THEN BEGIN
 IF resample GT 1 THEN BEGIN
  data = data_
  x    = x_
  y    = y_
 ENDIF
ENDIF

RETURN
END



PRO BLKCONTOUR, data1, x, y,    $
                LEVELS = lvls, $
                C_COLORS = col_v,$
                YTITLE = ytitle, XTITLE = xtitle, $
                XRANGE = xrange, XSTYLE = xstyle, $
                YRANGE = yrange, YSTYLE = ystyle, $
                _EXTRA = _extra

data = REFORM(data1)
nx = N_ELEMENTS(x)
ny = N_ELEMENTS(y)

sz = SIZE(data)
IF sz[0] GT 2 THEN MESSAGE, 'Z must be 2-dimensional'
IF sz[1] NE nx OR sz[2] NE ny THEN MESSAGE, 'Dimensions of Z,X,Y are not compactible'

ncolor = N_ELEMENTS(col_v)

;* boundary points *;
x1 = 0.5*(x[1:*]+x)
y1 = 0.5*(y[1:*]+y)
x1 = [2.*x[0]-x1[0],x1,2.*x[nx-1]-x1[nx-2]]
y1 = [2.*y[0]-y1[0],y1,2.*y[ny-1]-y1[ny-2]]

ystyle_ = ystyle MOD 4
xstyle_ = xstyle MOD 4

PLOT, x1,y1,/NODATA, $
      XRANGE = xrange, YSTYLE = ystyle_+4, $
      YRANGE = yrange, XSTYLE = xstyle_+4, $
      _EXTRA = _extra

FOR i=0,nx-1 DO BEGIN
  FOR j=0,ny-1 DO BEGIN
    IF data[i,j] EQ MAX(lvls) THEN BEGIN
      kc = ncolor-2
    ENDIF ELSE BEGIN
      kc = WHERE(data[i,j] GE lvls AND data[i,j] LT lvls[1:*],count)
      IF count EQ 0 THEN kc=ncolor-1
    ENDELSE
    POLYFILL,[x1[i],x1[i],x1[i+1],x1[i+1],x1[i]],$
             [y1[j],y1[j+1],y1[j+1],y1[j],y1[j]],$
             COLOR=col_v[MEAN(kc)],NOCLIP=0
  ENDFOR
ENDFOR

;* Save the old color *;
TVLCT, R0, G0, B0, /GET
LOADCT, 0, /SILENT

!P.MULTI[0] = !P.MULTI[0] EQ 0 ? 1 : !P.MULTI[0]+1
PLOT, x1,y1,/NODATA, $
      YTITLE = ytitle, XTITLE = xtitle, $
      XRANGE = xrange, YSTYLE = ystyle, $
      YRANGE = yrange, XSTYLE = xstyle, $
      _EXTRA = _extra

;* Restore the old color *;
TVLCT, R0, G0, B0

RETURN
END
