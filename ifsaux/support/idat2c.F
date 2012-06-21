      FUNCTION IDAT2C(KD,KM,KY)
C
C             THIS FUNCTION RETURNS CENTURY DAY GIVEN
C             KD        DAY
C             KM        MONTH
C             KY        YEAR (19XX OR XX)
C
C----------------------------------------------------------------------
C
      DIMENSION IDAYS(12),JDAYS(12)
      DATA IDAYS/0,31,59,90,120,151,181,212,243,273,304,334/
      DATA JDAYS/0,31,60,91,121,152,182,213,244,274,305,335/
      IY=MOD(KY,100)
      IYDAY=IDAYS(KM)+KD
      IF (MOD(IY,4).EQ.0) IYDAY=JDAYS(KM)+KD
      ILY=(IY-1)/4
      IDAT2C=IY*365+ILY+IYDAY
      RETURN
      END
