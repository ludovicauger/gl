FUNCTION CleanStr, str, comsign

; str = STRTRIM(str, 2)
; pos = STRPOS(str, comsign)
; IF pos LT 0 THEN BEGIN
;   strC = str
; ENDIF ELSE BEGIN
;   if pos EQ 0 then begin
;     strC = ''
;   endif else begin
;     strC = STRTRIM(STRMID(str, 0, pos),2)
;   endelse
; ENDELSE

strC = STRTRIM(str, 2)

FOR k=0,STRLEN(comsign)-1 DO BEGIN
  pos = STRPOS(strC, STRMID(comsign,k,1))
  IF pos GE 0 THEN BEGIN
    if pos EQ 0 then begin
      strC = ''
    endif else begin
      strC = STRTRIM(STRMID(str, 0, pos),2)
    endelse
  ENDIF
ENDFOR

RETURN, strC
END


FUNCTION ReadRow, uun, comsign, NULL = null

IF N_PARAMS() EQ 1 THEN comsign = '%'
str_out = ''
null = 0

WHILE STRLEN(str_out) EQ 0 DO BEGIN
  IF NOT EOF(uun) THEN BEGIN
    READF, uun, str_out
    str_out = CleanStr(str_out, comsign)
  ENDIF ELSE BEGIN
    null = 1
    BREAK
  ENDELSE
ENDWHILE

RETURN, str_out
END


FUNCTION LoadData, filen,                 $
                   HEADER = header,       $
                   COMSIGN = comsign,     $
                   SPLITSIGN = splitsign, $
                   ROW = row,             $
                   STATUS = status,       $
                   LINESKIP = lineskip,   $
                   MAXCOUNT = maxcount,   $
                   CHARACTER = character, $
                   IGNORE = ignore,       $
                   COUNT = count

count = 0L
status = 1

IF KEYWORD_SET(ROW) THEN BEGIN
  status = 0
  PRINT, "  %% LoadData: ROW function is currently not developed."
  RETURN, -99999
ENDIF

;* Default comment sign *;
IF N_ELEMENTS(comsign) EQ 0 THEN comsign = "%"

;* Open the data file *;
OPENR, uun_r, filen, /GET_LUN

IF N_ELEMENTS(lineskip) NE 0 THEN BEGIN
  aa = ''
  FOR j=1,lineskip DO READF, uun_r, aa
ENDIF

IF ARG_PRESENT(HEADER) THEN BEGIN
  ;* The header is assumed to exist on the first UNCOMMENTED row *;
  if N_ELEMENTS(splitsign) ne 0 then begin
    header = STRING(STRSPLIT(ReadRow(uun_r, comsign),splitsign, /EXTRACT))
  endif else begin
    header = STRING(STRSPLIT(ReadRow(uun_r, comsign), /EXTRACT))
  endelse
ENDIF

WHILE NOT EOF(uun_r) DO BEGIN
  
  ;* Pass the job of reading data to a routine *;
  ;* which would neglect all the comments.     *;
  ;* The output is a 'cleaned' data string.    *;
  strC = ReadRow(uun_r, comsign, NULL = null)

  IF NOT null THEN BEGIN
    ;* Convert the string into data *;
    if N_ELEMENTS(splitsign) ne 0 then begin
      IF KEYWORD_SET(CHARACTER) THEN $
        data1 = STRSPLIT(strC, splitsign, /EXTRACT) $
      ELSE $
        data1 = FLOAT(STRSPLIT(strC, splitsign, /EXTRACT))
    endif else begin
      IF KEYWORD_SET(CHARACTER) THEN $
        data1 = STRSPLIT(strC, /EXTRACT) $
      ELSE $
        data1 = FLOAT(STRSPLIT(strC, /EXTRACT))
    endelse

    ;* Append to the data set *;
    IF N_ELEMENTS(data) EQ 0 THEN BEGIN
      data = data1
      count += 1L
      nn = N_ELEMENTS(data1)
    ENDIF ELSE BEGIN
      IF N_ELEMENTS(data1) NE nn THEN BEGIN
        IF ~KEYWORD_SET(IGNORE) THEN BEGIN
          MESSAGE, strC
        ENDIF
      ENDIF ELSE BEGIN
        data = [[data],[data1]]
        count += 1L
      ENDELSE
    ENDELSE

    IF N_ELEMENTS(maxcount) THEN $
      IF count GE maxcount THEN BREAK

  ENDIF
  
ENDWHILE 

;* If not any data in the file *;
IF N_ELEMENTS(data) EQ 0 THEN data = -9999.99

CLOSE, uun_r
FREE_LUN, uun_r

RETURN, data
END


PRO testLoadData

data = LoadData('C:\drugcost.txt', HEADER = header)
PRINT, data

RETURN
END
