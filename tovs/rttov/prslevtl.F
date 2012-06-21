      SUBROUTINE PRSLEVTL(PRES,KLEV,PFRAC,KNPF)
C
C**** *PRSLEVTL* - TL OF LOCATION GIVEN PRES ON ARRAY OF FIXED LEVELS.
C
C     PURPOSE.
C     --------
C          TL OF ROUTINE TO
C          FIND THE INDICES AND FRACTIONAL LEVELS LOCATING
C          GIVEN PRESSURES ON AN ARRAY OF FIXED PRESSURE LEVELS.
C
C**   INTERFACE.
C     ----------
C          *CALL* *PRSLEVTL(PRES,KLEV,PFRAC,KNPF)
C               *PRES*  -  INPUT ARRAY OF TLS OF PRESSURES
C               *KLEV*  -  INPUT ARRAY OF LEVEL INDICES (NEAREST
C                          LEVELS .GE. GIVEN PRESSURES)
C               *PFRAC* -  OUTPUT ARRAY OF TLS OF FRACTIONS BY WHICH
C                          GIVEN PRESSURES ARE BETWEEN LEVEL KLEV AND
C                          ADJACENT LEVEL OF LOWER PRESSURE
C               *KNPF*  -  NO. OF PRESSURES TO BE PROCESSED.
C          EXCEPTION: IF PRESSURE GREATER THAN HIGHEST VALUE IN FIXED,
C          LEVELS, SET *KLEV*=LAST LEVEL, AND THEN *PFRAC* IS NEGATIVE.
C
C     METHOD.
C     -------
C          LINEAR INTERPOLATION IN PRESSURE.
C
C     EXTERNALS.
C     ----------
C          NONE.
C
C     REFERENCE.
C     ----------
C          ECMWF TECH MEM 176.
C
C     AUTHOR.
C     -------
C          J.R.EYRE       *ECMWF*        6/12/90.
C
C     MODIFICATIONS.
C     --------------
C          NONE.
C
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "cparam.h"
#include "prfcon.h"
C
      REAL PRES(*),PFRAC(*)
      INTEGER KLEV(*)
C
C     -----------------------------------------------------------------
C*         1.   FIND NEAREST LEVEL AND CALCULATE FRACTIONAL PRESSURE.
C               ---- ------- ----- --- --------- ---------- --------
 100  CONTINUE
      DO 120 J=1,KNPF                         !
           ILEV=KLEV(J)                       !
           PFRAC(J)=-PRES(J)/DPRES(ILEV)      !
 120  CONTINUE                                !
C
C     -----------------------------------------------------------------
C
      RETURN
      END



