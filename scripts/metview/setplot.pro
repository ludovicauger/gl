PRO SetPlot, filert, EPS = eps, JPEG   = jpeg,   JPG = jpg, $
                     PS  = ps,  PNG    = png,    $
                     PDF = pdf, CROP   = crop, $
                     OPEN = open, CLOSE = close, $
                     RESPNG = respng, $
                     _EXTRA = _extra
COMMON PLOTIO, base, eps_, jpeg_, ps_, png_, pdf_, crop_, respng_

;* Default is open a plot window *;
IF ~KEYWORD_SET(CLOSE) THEN OPEN=1

IF KEYWORD_SET(OPEN) THEN BEGIN

        IF N_ELEMENTS(filert) EQ 0 THEN filert='output'
        base = FILE_DIRNAME(filert) + $
               '/' + FILE_BASENAME(filert, '.ps')
        base = FILE_DIRNAME(base) + $
               '/' + FILE_BASENAME(base, '.pdf')
        base = FILE_DIRNAME(base) + $
               '/' + FILE_BASENAME(base, '.eps')
        eps_    = KEYWORD_SET(EPS)
        jpeg_   = KEYWORD_SET(JPEG) OR KEYWORD_SET(JPG)
        png_    = KEYWORD_SET(PNG)
        ps_     = KEYWORD_SET(PS)
        crop_   = KEYWORD_SET(CROP)
        pdf_    = KEYWORD_SET(PDF) OR ~(eps_ OR jpeg_ OR png_ OR ps_)
        IF N_ELEMENTS(respng) EQ 0 THEN respng_=1000 ELSE respng_=respng
        SET_PLOT, 'ps'
        !P.MULTI = [0,1,2]
        !P.CHARSIZE = 2.3
        !P.CHARTHICK = 3
        !P.THICK = 4 ; !P.THICK = 10
        !X.THICK = 2.5
        !Y.THICK = 2.5
        !P.FONT = 1
        !X.MINOR = 1
        !Y.MINOR = 1
        !X.TICKLEN = 1.5*!P.TICKLEN
        !Y.MARGIN = [3,1.5]
        !X.MARGIN = [10,2]
        !X.STYLE = 1
        !Y.STYLE = 1
        DEVICE, /PORTRAIT, _EXTRA=_extra;LANGUAGE_LEVEL=2
        DEVICE, FILENAME = base+'.ps', /INCHES, /TT_FONT, $
                SET_FONT = 'Helvetica', /COLOR, $
                XOFFSET = -.2, YOFFSET = .2, $
                YSIZE = 10.5, XSIZE = 7.7
        ;DEVICE, ENCAPSULATED = KEYWORD_SET(EPS)
        LOADCT, 39, /SILENT

ENDIF ELSE BEGIN

        DEVICE, /CLOSE
        IF eps_ OR jpeg_ OR png_ THEN BEGIN
           ;SPAWN, 'ps2eps -q -f -l -B ' + base + '.ps'
           ;SPAWN, 'ps2eps -q -f -l -s b0 -B -C -F -n ' + base + '.ps'
           SPAWN, 'ps2eps -q -f -l -s b0 -B -F -n ' + base + '.ps'
;            IF FILE_DIRNAME(base) NE '.' THEN BEGIN
;              SPAWN, 'mv '+FILE_BASENAME(base)+'.eps '+base+'.eps'
;            ENDIF
           ;SPAWN, 'epstopdf ' + base + '.eps'  ;* Create PDF
           IF eps_ THEN BEGIN
             PRINT, '  ##'
             PRINT, '  ## '+base + '.eps Created ...'
             PRINT, '  ##'
           ENDIF
           IF jpeg_ THEN BEGIN
             SPAWN, 'convert ' + base + '.eps -resize 800x800 ' + base + '.jpeg'
             IF ~eps_ THEN FILE_DELETE, base+'.eps'
             PRINT, '  ##'
             PRINT, '  ## '+base + '.jpeg Created ...'
             PRINT, '  ##'
           ENDIF
           IF png_ THEN BEGIN
             srespng = STRTRIM(STRING(respng_,FORMAT='(I)'),2)
             SPAWN, 'pstopnm -xborder 0 -yborder 0 '+$
;                    '-portrait -xsize=2500 '+base+'.eps', $  ;* High res
;                    '-portrait -xsize=1000 '+base+'.eps', $  ;* Low res
                    '-portrait -xsize='+srespng+' '+base+'.eps', $
                    log
             SPAWN, 'pnmtopng '+base+'.eps001.ppm > '+base+'.png'
             IF ~eps_ THEN FILE_DELETE, base+'.eps'
             SPAWN, 'rm -f '+base+'.eps001.ppm'
             PRINT, '  ##'
             PRINT, '  ## '+base + '.png Created ...'
             PRINT, '  ##'
           ENDIF
        ENDIF
    ;   IF pdf_ THEN BEGIN
    ;     SPAWN, 'ps2pdf ' + base + '.ps ' + base + '.pdf'
    ;     IF crop_ THEN BEGIN
    ;       SPAWN, 'pdfcrop --margins 5 --noverbose '+base+'.pdf', log
    ;       SPAWN, 'mv -f '+base+'-crop.pdf '+base+'.pdf'
    ;     ENDIF
    ;     PRINT, '  ##'
    ;     PRINT, '  ## '+base + '.pdf Created ...'
    ;     PRINT, '  ##'
    ;   ENDIF
    ;   IF NOT ps_ THEN FILE_DELETE, base + '.ps' ELSE BEGIN
    ;     PRINT, '  ##'
    ;     PRINT, '  ## '+base + '.ps Created ...'
    ;     PRINT, '  ##'
    ;   ENDELSE

ENDELSE

RETURN
END
