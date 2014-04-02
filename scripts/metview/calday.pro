;====================================================================================;
;Function: CalDay
;====================================================================================;
;Description:  Returns a string of calender date from a Julian date
;Arguments:    juldate - a scalar/array of Julian dates
;Author:       King-Fai Li, Caltech GPS
;Arguments:    juldate - LONG
;                        Julian Date of the day being interested
;                        Can be an array or a scalar
;Returns:      calendar date - STRING
;Inputs:       None
;Outputs:      None
;Keywords:     FORMAT - STRING
;                       Format of the output Calendar date
;                       e.g. January 13, 2001
;                         'mmddyy' = 01/13/2001  (default)
;                         'yymmdd' = 2001/01/03
;                         'yymmm'  = 2001/Jan
;              SEPSIGN - STRING
;                        The separation sign between date, month and year
;                       e.g. IF SEPSIGN='-', then
;                            January 13, 2001 will be 01-13-2001
;Modification History:
;     July 2010 - Added several date formats
;     Sep  2010 - Added inverse option

FUNCTION CalDay, juldate, FORMAT=format,SEPSIGN=sepsign, $
                          INVERSE=inverse,HOUR=hour

IF N_ELEMENTS(FORMAT) EQ 0 THEN format='mmddyyyy'
IF N_ELEMENTS(sepsign) EQ 0 THEN BEGIN
  CASE format OF
    'yyyymmmdd': sepsign='-'
    'yyyymmdd': sepsign=''
    ELSE: sepsign='/'
  ENDCASE
ENDIF

mntag = ['Jan','Feb','Mar','Apr','May','Jun', $
         'Jul','Aug','Sep','Oct','Nov','Dec']
lmntag = ['January','February','March','April','May','June', $
          'July','August','September','October','November','December']

;* Check if juldate is an array or scalar *;
sz = SIZE(juldate)
nday = sz[0] EQ 0 ? 1 : N_ELEMENTS(juldate)

calday1 =   ~KEYWORD_SET(INVERSE) ?  STRARR(nday) :              $
          ( ~KEYWORD_SET(HOUR)    ?  LONARR(nday) : DBLARR(nday) )

FOR iday = 0L, nday - 1L DO BEGIN

  IF ~KEYWORD_SET(INVERSE) THEN BEGIN
    CALDAT, juldate[iday], mn, dy, yr
  
    mn_str = STRING(mn,FORMAT='(I2.2)')
    dy_str = STRING(dy,FORMAT='(I2.2)')

    CASE format OF
      'mmmyyyy' : BEGIN
                    calday1[iday] = mntag[mn-1] + sepsign + $
                       STRCOMPRESS(STRING(yr),/REMOVE_ALL)
                  END
      'mmddyyyy': BEGIN
                    calday1[iday] = mn_str + sepsign + $
                       dy_str + sepsign + $
                       STRCOMPRESS(STRING(yr),/REMOVE_ALL)
                  END
      'yyyymmdd': BEGIN
                    calday1[iday] = $
                       STRCOMPRESS(STRING(yr),/REMOVE_ALL) + $
                       sepsign + mn_str + sepsign + dy_str
                  END
      'yyyymmmdd': BEGIN
                    calday1[iday] = $
                       STRCOMPRESS(STRING(yr),/REMOVE_ALL) + $
                       sepsign + mntag[mn-1] + sepsign + dy_str
                  END
      'mmmddyyyy': BEGIN
                    calday1[iday] = $
                       lmntag[mn-1] +' '+ dy_str + ', '+$
                       STRCOMPRESS(STRING(yr),/REMOVE_ALL)
                  END
      'smmmddyyyy': BEGIN
                      calday1[iday] = $
                         mntag[mn-1] +sepsign+ dy_str +sepsign+$
                         STRCOMPRESS(STRING(yr),/REMOVE_ALL)
                    END
      'yyyymmm': BEGIN
                   calday1[iday] = $
                       STRCOMPRESS(STRING(yr),/REMOVE_ALL) + $
                       sepsign + mntag[mn-1]
                 END
      'yyyymm': BEGIN
                   calday1[iday] = $
                       STRCOMPRESS(STRING(yr),/REMOVE_ALL) + $
                       sepsign + mn_str
                END
    ENDCASE
  ENDIF ELSE BEGIN
    IF STRLEN(STRCOMPRESS(SEPSIGN,/REM)) NE 0 THEN BEGIN
        str0 = STRSPLIT(juldate[iday],sepsign,/EX)
      IF format NE 'ddmmmyyyy' AND format NE 'smmmddyyyy' THEN $
        str0 = FIX(str0)
    ENDIF
    CASE format OF
      'mmddyyyy': BEGIN
                    IF STRLEN(STRCOMPRESS(SEPSIGN,/REM)) EQ 0 THEN BEGIN
                      yr0 = FIX(STRMID(juldate[iday],4,4))
                      mn0 = FIX(STRMID(juldate[iday],0,2))
                      dy0 = FIX(STRMID(juldate[iday],2,2))
                      calday1[iday] = JULDAY(mn0,dy0,yr0)
                    ENDIF ELSE calday1[iday]=JULDAY(str0[0],str0[1],str0[2])
                  END
      'yyyymmdd': BEGIN
                    IF STRLEN(STRCOMPRESS(SEPSIGN,/REM)) EQ 0 THEN BEGIN
                      yr0 = FIX(STRMID(juldate[iday],0,4))
                      mn0 = FIX(STRMID(juldate[iday],4,2))
                      dy0 = FIX(STRMID(juldate[iday],6,2))
                      calday1[iday] = JULDAY(mn0,dy0,yr0)
                    ENDIF ELSE calday1[iday]=JULDAY(str0[1],str0[2],str0[0])
                  END
      'yyyymm': BEGIN
                    IF STRLEN(STRCOMPRESS(SEPSIGN,/REM)) EQ 0 THEN BEGIN
                      yr0 = FIX(STRMID(juldate[iday],0,4))
                      mn0 = FIX(STRMID(juldate[iday],4,2))
                      dy0 = 15
                      calday1[iday] = JULDAY(mn0,dy0,yr0)
                    ENDIF ELSE calday1[iday]=JULDAY(str0[1],15,str0[0])
                  END
      'yymmdd': BEGIN
                  IF STRLEN(STRCOMPRESS(SEPSIGN,/REM)) EQ 0 THEN BEGIN
                      yr0 = FIX(STRMID(juldate[iday],0,2))
                      mn0 = FIX(STRMID(juldate[iday],2,2))
                      dy0 = FIX(STRMID(juldate[iday],4,2))
                      yr0+= yr0 GT 50 ? 1900:2000
                      calday1[iday] = JULDAY(mn0,dy0,yr0)
                  ENDIF ELSE calday1[iday]=JULDAY(str0[1],str0[2],str0[0])
                END
      'ddmmmyyyy': BEGIN
                     IF STRLEN(STRCOMPRESS(SEPSIGN,/REM)) EQ 0 THEN BEGIN
                       yr0 = FIX(STRMID(juldate[iday],5,4))
                       mn0 = STRMID(juldate[iday],2,3)
                       dy0 = FIX(STRMID(juldate[iday],0,2))
                       ;yr0+= yr0 GT 50 ? 1900:2000
                       i=WHERE(STRLOWCASE(mn0) EQ STRLOWCASE(mntag))
                       calday1[iday] = JULDAY(i+1,dy0,yr0)
                     ENDIF ELSE BEGIN
                       yr0 = FIX(str0[2])
                       i=WHERE(STRLOWCASE(str0[1]) EQ STRLOWCASE(mntag))
                       dy0 = FIX(str0[0])
                       calday1[iday] = JULDAY(i+1,dy0,yr0)
                     ENDELSE
                   END
      'smmmddyyyy': BEGIN
                     IF STRLEN(STRCOMPRESS(SEPSIGN,/REM)) EQ 0 THEN BEGIN
                       yr0 = FIX(STRMID(juldate[iday],5,4))
                       mn0 = STRMID(juldate[iday],0,3)
                       dy0 = FIX(STRMID(juldate[iday],3,2))
                       ;yr0+= yr0 GT 50 ? 1900:2000
                       i=WHERE(STRLOWCASE(mn0) EQ STRLOWCASE(mntag))
                       calday1[iday] = JULDAY(i+1,dy0,yr0)
                     ENDIF ELSE BEGIN
                       yr0 = FIX(str0[2])
                       i=WHERE(STRLOWCASE(str0[0]) EQ STRLOWCASE(mntag))
                       dy0 = FIX(str0[1])
                       calday1[iday] = JULDAY(i+1,dy0,yr0)
                     ENDELSE
                   END
    ENDCASE
    IF N_ELEMENTS(hour) THEN BEGIN
      ;* hour = "hh:mm:ss.ss" *;
      hour0 = STRSPLIT(hour,':.',/EX)
      calday1[iday] += -0.5D + (MACHAR(/DOUBLE)).EPS $
                      +hour0[0]/24.D +hour0[1]/24.D/60.D +hour0[2]/24.D/3600.D
    ENDIF
  ENDELSE
ENDFOR

IF sz[0] EQ 0 THEN BEGIN
  RETURN, calday1[0]
ENDIF ELSE BEGIN
  RETURN, calday1
ENDELSE
  
;* The program should not reach this line *;
PRINT, "  %% CalDay: Unknown Errors ... "
STOP
END
