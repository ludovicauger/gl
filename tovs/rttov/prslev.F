      SUBROUTINE PRSLEV(PRES,KLEV,PFRAC,KNPF)
C
C**** *PRSLEV* - LOCATE GIVEN PRESSURES ON ARRAY OF FIXED LEVELS.
C
C     PURPOSE.
C     --------
C          FINDS THE INDICES AND FRACTIONAL LEVELS LOCATING
C          GIVEN PRESSURES ON AN ARRAY OF FIXED PRESSURE LEVELS.
C
C**   INTERFACE.
C     ----------
C          *CALL* *PRSLEV(PRES,KLEV,PFRAC,KNPF)
C               *PRES*  -  INPUT ARRAY OF PRESSURES TO BE LOCATED
C               *KLEV*  -  OUTPUT ARRAY OF LEVEL INDICES (NEAREST
C                          LEVELS .GE. GIVEN PRESSURES)
C               *PFRAC* -  OUTPUT ARRAY OF FRACTIONS BY WHICH GIVEN
C                          PRESSURES ARE BETWEEN LEVEL KLEV AND
C                          ADJACENT LEVEL OF LOWER PRESSURE
C               *KNPF*  -  NO. OF PRESSURES TO BE PROCESSED .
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
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "cparam.h"
#include "prfcon.h"
C
      INTEGER, INTENT(IN) :: KNPF
      REAL PRES(KNPF),PFRAC(KNPF)
      INTEGER KLEV(KNPF),ILEV
C
C     -----------------------------------------------------------------
C*         1.   FIND NEAREST LEVEL AND CALCULATE FRACTIONAL PRESSURE.
C               ---- ------- ----- --- --------- ---------- --------
 100  CONTINUE
      DO 120 J=1,KNPF
           DO 110 JL=JPLEV,2,-1
                IF (PRES(J).GT.XPRES(JL)) THEN
                     ILEV=MIN((JL+1),JPLEV)
                     KLEV(J)=ILEV
                     PFRAC(J)=(XPRES(ILEV)-PRES(J))/DPRES(ILEV)
                     GOTO 115
                ENDIF
 110       CONTINUE
 115       CONTINUE
 120  CONTINUE
C
C     -----------------------------------------------------------------
C
      RETURN
      END



