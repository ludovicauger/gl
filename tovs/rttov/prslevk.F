      SUBROUTINE PRSLEVK(PRES,KLEV,PFRAC,KNPF,KPROF,KNCHPF)
C
C**** *PRSLEVK* - K OF LOCATION GIVEN PRES ON ARRAY OF FIXED LEVELS.
C
C     PURPOSE.
C     --------
C          K OF ROUTINE TO
C          FIND THE INDICES AND FRACTIONAL LEVELS LOCATING
C          GIVEN PRESSURES ON AN ARRAY OF FIXED PRESSURE LEVELS.
C
C**   INTERFACE.
C     ----------
C          *CALL* *PRSLEVK(PRES,KLEV,PFRAC,KNPF,KPROF,KNCHPF)
C               *PRES*  -  OUTPUT ARRAY OF ADS OF PRESSURES
C               *KLEV*  -  INPUT ARRAY OF LEVEL INDICES (NEAREST
C                          LEVELS .GE. GIVEN PRESSURES)
C               *PFRAC* -  INPUT ARRAY OF ADS OF FRACTIONS BY WHICH
C                          GIVEN PRESSURES ARE BETWEEN LEVEL KLEV AND
C                          ADJACENT LEVEL OF LOWER PRESSURE
C               *KNPF*  -  NO. OF PRESSURES TO BE PROCESSED.
C               *KPROF* -  INPUT ARRAY OF PROFILE INDICES (*KNCHPF*)
C               *KNCHPF* - INPUT NUMBER OF RADIANCES (=CHANS*PROFS USED)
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
      INTEGER, INTENT(IN) :: KNPF, KNCHPF
      REAL PRES(KNCHPF),PFRAC(KNCHPF)
      INTEGER KLEV(KNPF),KPROF(KNCHPF)
C
C     -----------------------------------------------------------------
C*         1.   FIND NEAREST LEVEL AND CALCULATE FRACTIONAL PRESSURE.
C               ---- ------- ----- --- --------- ---------- --------
 100  CONTINUE
      DO 120 J=1,KNCHPF                         !
           JPK=KPROF(J)
           ILEV=KLEV(JPK)                       !
           PRES(J)=-PFRAC(J)/DPRES(ILEV)      !
 120  CONTINUE                                !
C
C     -----------------------------------------------------------------
C
      RETURN
      END



