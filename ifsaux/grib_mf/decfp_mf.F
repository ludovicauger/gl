      SUBROUTINE DECFP_MF (PFVAL,KEXP,KMANT)
C
C********************************************************************
C*
C*    NAME      : DECFP
C*
C*    FUNCTION  : DECODE GRIB CODE REPRESENTATION TO
C*                FLOATING POINT NUMBER.
C*
C*    INPUT     : KEXP  - 8 BIT SIGNED EXPONENT
C*                KMANT - 24 BIT MANTISSA
C*
C*    OUTPUT    : PFVAL - FLOATING POINT NUMBER
C*                KEXP  - UNCHANGED
C*                KMANT - UNCHANGED
C*
C*    JOHN HENNESSY , ECMWF , 15TH APRIL 1985
C*
C*    Modified by Jean CLOCHARD, February 1990, to comply with "DOCTOR",
C*    and to get a more straight-forward code.
C*
C********************************************************************
C
C
C      Direct decoding, depending on sign bit, included in KEXP.
C
C
      IF (KEXP.LT.128) THEN
        PFVAL = KMANT*16.**(KEXP-70)
      ELSE
        PFVAL = -KMANT*16.**(KEXP-198)
      ENDIF
C
C
      RETURN
      END
