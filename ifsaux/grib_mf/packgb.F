      SUBROUTINE PACKGB ( PFDATA, KPACKD, PREFER, PSCALE, KLENG )
C
C********************************************************************
C*
C*    NAME      : PACKGB
C*
C*    FUNCTION  : COMPUTES INDIVIDUAL "PACKED" VALUES (FIELD FOR GRIB),
C*                THE RESULT CONSISTS OF ONE DATA READY TO PACK
C*                WITHIN A BIT STRING PER COMPUTER WORD.
C*                   This subroutine has been designed to avoid explicit
C*                mixed use of REAL and INTEGER type values within the
C*                dummy-argument array PFDATA of CODEGA, this explicit
C*                use leading to non-standard code. The following code
C*                enables use of the same actual argument for the 2
C*                dummy-argument arrays.
C*
C*    INPUT     : PFDATA - FLOATING-POINT VALUES TO BE PACKED.
C*                PREFER - REFERENCE VALUE OF THE FIELD: SHOULD BE THE
C*                         MINIMUM VALUE, OR AN "UNDER-APPROXIMATION"
C*                         OF THE MINIMUM VALUE).
C*                PSCALE - SCALING FACTOR.
C*                KLENG  - NUMBER OF VALUES TO TREAT.
C*
C*    OUTPUT    : KPACKD - (POSITIVE) INTEGER VALUES "READY TO PACK"
C*
C*    AUTHOR    : J.CLOCHARD, FRENCH WEATHER SERVICE, 01/03/90.
C*
C********************************************************************
C*
#ifdef CRAY
#define STRIDE 1
#else
#define STRIDE 2
#endif
C
!
! If integers are on 32 bits, don't be afraid by the number of bits of the 
! real argument which is real and on 64 bits ... it's a trick : we pack 
! PFDATA to KPDATA in the same area, but with half bit and we are kind 
! enought to have a stride of 2 to access KPDATA ... ! (see also packgb.F)
!
      INTEGER KPACKD (STRIDE*KLENG)
C
      REAL    PFDATA (KLENG)
C**
C     1.  -  STRAIGHT-FORWARD COMPUTING.
C
      DO 101 J=1,KLENG
      JJ=STRIDE*J
      KPACKD(JJ)=NINT ( ( PFDATA(J) - PREFER ) * PSCALE )
  101 CONTINUE
C
      RETURN
      END
