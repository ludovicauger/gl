FUNCTION LongLab, axis, index, number_, NOPLOT=noplot
  number = (number_ MOD 360.)
  ; A special case.
  IF number EQ 0 THEN RETURN, (KEYWORD_SET(NOPLOT)?'0':'0!Uo!N')
  IF number LT 0 THEN $
    RETURN,STRTRIM(STRING(-1.*number,FORMAT='(I3)'),2)+$
           (KEYWORD_SET(NOPLOT)?'W':'!Uo!NW')
  IF number GT 180 THEN $
    RETURN,STRTRIM(STRING(360.-number,FORMAT='(I3)'),2)+$
           (KEYWORD_SET(NOPLOT)?'W':'!Uo!NW')
RETURN, STRTRIM(STRING(number,FORMAT='(I3)'),2)+$
           (KEYWORD_SET(NOPLOT)?'E':'!Uo!NE')
END

FUNCTION LatLab, axis, index, number, NOPLOT=noplot
  ; A special case.
  IF number EQ 0 THEN RETURN, (KEYWORD_SET(NOPLOT)?'0':'0!Uo!N')
  IF number LT 0 THEN $
    RETURN,STRTRIM(STRING(-1.*number,FORMAT='(I3)'),2)+$
           (KEYWORD_SET(NOPLOT)?'S':'!Uo!NS')
RETURN, STRTRIM(STRING(number,FORMAT='(I3)'),2)+$
           (KEYWORD_SET(NOPLOT)?'N':'!Uo!NN')
END
