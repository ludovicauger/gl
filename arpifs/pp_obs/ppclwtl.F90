SUBROUTINE PPCLWTL(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,&
                   &PRPRES,LDBELO,LDBELS,LDBLOW,LDBLES,&
                   &PRXP,PRXPD,PCLWF,&
                   &PCLWPP,&
                   &PRXP5,PRXPD5,PCLWF5)

!**** *PPCLWTL * - POST-PROCESS CLOUD LIQUID WATER (TL)

!     PURPOSE.
!     --------
!        PERFORMS THE VERTICAL INTERPOLATION OF CLOUD LIQUID WATER
!     TO A GIVEN LEVEL.

!**   INTERFACE.
!     ----------
!        *CALL* *PPCLWTL(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
!                        PRPRES,LDBELO,LDBELS,LDBLOW,LDBLES,
!                        PRXP,PRXPD,PCLWF,
!                        PCLWPP,
!                        PRXP5,PRXPD5,PCLWF5)

!        EXPLICIT ARGUMENTS
!        --------------------

!        KPROMA                    - HORIZONTAL DIMENSION.             (INPUT-C)
!        KSTART                    - START OF WORK.                    (INPUT-C)
!        KPROF                     - DEPTH OF WORK.                    (INPUT-C)
!        KFLEV                     - NUMBER OF INPUT PRESSURE LEVELS   (INPUT-C)
!        KLEVP                     - NUMBER OF OUTPUT PRESSURE LEVELS  (INPUT-C)
!        KLOLEV                    - BEGINING FOR THE INTERPOLATION    (INPUT-C)
!        KLEVB(KPROMA,KLEVP,NPPM)  - INPUT LEVEL BELOW PRPRES          (INPUT-C)
!                                    (SEE PPFLEV)
!        PRPRES(KPROMA,KFLEV)       - POST-PROCESS   LEVEL PRESSURES.   (INPUT-C)
!        LDBELO(KPROMA,KLEVP)      - .TRUE. IF PRESSURE IS UNDER
!                                     LOWEST (FULL) MODEL LEVEL        (INPUT-C)
!        LDBELS(KPROMA,KLEVP)      - .TRUE. IF PRESSURE IS UNDER
!                                     MODEL SURFACE                    (INPUT-C)
!        LDBLOW                    - .TRUE. IF LDBELO(J) IS CONTAINING
!                                    AT LEAST ONE .TRUE.               (INPUT-C)
!        LDBLES                    - .TRUE. IF LDBELS(J) IS CONTAINING
!                                    AT LEAST ONE .TRUE.               (INPUT-C)
!        PRXP(KPROMA,0:KFLEV,NPPM) - HALF,FULL AND LN HALF,FULL LEVEL
!                                    PRESSURES (SEE PPINIT)            (INPUT)
!        PRXPD(KPROMA,0:KFLEV,NPPM)- 1./D(P) AND 1./D(LN(P))           (INPUT)
!        PCLWF(KPROMA,0:KFLEV)     - CLOUD LW ON FULL INPUT LEVELS     (INPUT)

!        PCLWPP(KPROMA,KLEVP)      - POST-PROCESSED CLOUD LW           (OUTPUT)

!        IMPLICIT ARGUMENTS :  CONSTANTS FROM YOMCST AND YOMSTA.
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.  PPINTP - LINEAR INTERPOLATION
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        D. VASILJEVIC  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 93-01-12
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NPPM


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KLEVP
INTEGER_M :: KLOLEV
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART


INTEGER_M :: KLEVB(KPROMA,KLEVP,NPPM)
REAL_B :: PRXP(KPROMA,0:KFLEV,NPPM)
REAL_B :: PRXPD(KPROMA,0:KFLEV,NPPM)
REAL_B :: PRPRES(KPROMA,KLEVP)
LOGICAL LDBELO(KPROMA,KLEVP)
LOGICAL LDBELS(KPROMA,KLEVP)
LOGICAL LDBLOW(KLEVP)
LOGICAL LDBLES(KLEVP)
REAL_B :: PCLWF(KPROMA,0:KFLEV)
REAL_B :: PCLWPP(KPROMA,KLEVP)
REAL_B :: PRXP5(KPROMA,0:KFLEV,NPPM)
REAL_B :: PRXPD5(KPROMA,0:KFLEV,NPPM)
REAL_B :: PCLWF5(KPROMA,0:KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ISLCT, JL, JLEVP


!     ------------------------------------------------------------------

!*       1.    POST-PROCESS CLOUD LIQUID WATER (CLW)
!              -------------------------------------


!*       1.1   PREPARE FOR EXTRAPOLATION ABOVE TOP


DO JL=KSTART,KPROF
  PCLWF5(JL,0)=PCLWF5(JL,1)
  PCLWF(JL,0)=PCLWF(JL,1)
ENDDO

!*       1.2   INTERPOLATE CLW

ISLCT=2
CALL PPINTPTL(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,&
            &KLEVB,ISLCT,&
            &LDBELO,LDBLOW,PRPRES,PRXP,PRXPD,&
            &PCLWF,PCLWPP,&
            &PRXP5,PRXPD5,PCLWF5)

!*       1.3   INTERPOLATE BETWEEN LOWEST LEVEL AND SURFACE.

DO JLEVP=KLOLEV,KLEVP
  IF (LDBLOW(JLEVP)) THEN
    DO JL=KSTART,KPROF
      IF(LDBELO(JL,JLEVP).AND..NOT.LDBELS(JL,JLEVP) ) THEN
        PCLWPP(JL,JLEVP)=PCLWF(JL,KFLEV)
      ENDIF
    ENDDO
  ENDIF
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE PPCLWTL


