      SUBROUTINE UNPAGB ( KPDATA, PFDATA, PMIN, PMAX, KBITS, PSCALE,
     S                    KLENG, LDARPE )
C
C********************************************************************
C*
C*    NAME      : UNPAGB
C*
C*    FUNCTION  : COMPUTES INDIVIDUAL "UNPACKED" VALUES (FIELD FROM GRIB
C*                ), THE INPUT CONSISTING OF ONE DATA JUST UNPACKED
C*                FROM A BIT STRING PER COMPUTER WORD.
C*                   This subroutine has been designed to avoid explicit
C*                mixed use of REAL and INTEGER type values within the
C*                dummy-argument array PFDATA of DECOGA, this explicit
C*                use leading to non-standard code. The following code
C*                enables use of the same actual argument for the 2
C*                dummy-argument arrays.
C*
C*    INPUT     : KPDATA - (POSITIVE) INTEGER VALUES "JUST UNPACKED"
C*                PMIN   - MINIMUM VALUE, OR AN "UNDER-APPROXIMATION"
C*                         OF THE MINIMUM VALUE).
C*                PMAX   - MAXIMUM VALUE, OR A "OVER-APPROXIMATION"
C*                         OF THE MAXIMUM VALUE).
C*                KBITS  - NUMBER OF BITS PER CODED VALUE.
C*                PSCALE - SCALE FACTOR TO APPLY.
C*                KLENG  - NUMBER OF VALUES TO BE TREATED.
C*                LDARPE  - .TRUE., modifications for ARPEGE coding
C*                                  have been included when coding data;
C*                          .FALSE., no such modifications.
C*
C*    PMAX and KBITS are used only if LDARPE is .TRUE. .
C*
C*
C*    OUTPUT    : PFDATA - FLOATING-POINT VALUES.
C*
C*    AUTHOR    : J.CLOCHARD, FRENCH WEATHER SERVICE, 01/03/90.
C*
C********************************************************************
C*
#ifdef CRAY
#define TODBLE FLOAT
#define STRIDE 1
#else
#define TODBLE DBLE
#define STRIDE 2
#endif
C
!
! If integers are on 32 bits, don't be afraid by the number of bits of the 
! real argument which is real and on 64 bits ... it's a trick : we unpack 
! KPDATA to PFDATA in the same area, but we are kind enought to have a
! stride of 2 to access KPDATA ... ! (see also packgb.F)
!
      INTEGER KPDATA (STRIDE*KLENG)
C
      REAL    PFDATA (KLENG)
C
      LOGICAL LDARPE
C
      IF (LDARPE) THEN
C**
C     1.  -  DIRECT COMPUTING WITH 2 CASES, WHICH ENABLES PERFECT
C            RESPECT OF MINIMUM AND MAXIMUM PROVIDED THAT PMIN AND PMAX
C            ARE THESE VALUES.
C
        IAUXI1=2**(KBITS-1)
        IAUXI2=2*IAUXI1-1
C
C            Here, PSCALE is (PMAX-PMIN)/(FLOAT(IAUXI2).
C
        DO 101 J=KLENG,1,-1
C
        JJ=STRIDE*J
        IF (KPDATA(JJ).LT.IAUXI1) THEN
          PFDATA(J)=PMIN+PSCALE*TODBLE (KPDATA(JJ))
        ELSE
          PFDATA(J)=PMAX-PSCALE*TODBLE (IAUXI2-KPDATA(JJ))
        ENDIF
C
  101   CONTINUE
C
      ELSE
C**
C     2.  -  DIRECT COMPUTING, WHICH ENABLES PERFECT RESPECT
C            OF MINIMUM PROVIDED THAT PMIN IS THIS VALUE.
C       (in standard GRIB, there is no estimation of the field maximum,
C        just a "gross" over-approximation can be given)
C
        DO 201 J=KLENG,1,-1
        JJ=STRIDE*J
        PFDATA(J)=PMIN+PSCALE*TODBLE (KPDATA(JJ))
  201   CONTINUE
C
      ENDIF
C
      RETURN
      END
