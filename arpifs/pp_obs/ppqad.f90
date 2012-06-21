SUBROUTINE PPQAD(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,&
               &KLEVB,PRPRES,LDBELO,LDBLOW,&
               &PRXP,PRXPD,PQF,&
               &PQPP,&
               &PRXP5,PRXPD5,PQF5)

!**** *PPQAD* - POST-PROCESS SPECIFIC HUMIDITY - ADJOINT

!     PURPOSE.
!     --------
!           PERFORMS THE VERTICAL INTERPOLATION OF SPECIFIC HUMIDITY GIVEN
!       MODEL CO-ORDINATE LEVEL.

!**   INTERFACE.
!     ----------
!        *CALL* *PPQAD(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
!                    PRPRES,LDBELO,LDBLOW,PRXP,PRXPD,
!                    PQF,PQPP,PRXP5,PRXPD5,PQF5)

!        EXPLICIT ARGUMENTS
!        --------------------

!        KPROMA                    - HORIZONTAL DIMENSION.             (INPUT-C)
!        KSTART                    - START OF WORK.                    (INPUT-C)
!        KPROF                     - DEPTH OF WORK.                    (INPUT-C)
!        KFLEV                     - NUMBER OF INPUT PRESSURE LEVELS   (INPUT-C)
!        KLEVP                     - NUMBER OF OUTPUT PRESSURE LEVELS  (INPUT-C)
!        KLEVB(KPROMA,KLEVP,NPPM)  - INPUT LEVEL BELOW PRPRES          (INPUT-C)
!                                    (SEE PPFLEV)
!        PRPRES(KPROMA,KLEVP)      - POST PROCESS LEVEL PRESSURES      (INPUT_C)
!        LDBELO(KPROMA,KLEVP)      - .TRUE. IF PRESSURE IS UNDER
!                                     LOWEST (FULL) MODEL LEVEL        (INPUT-C)
!        LDBLOW(KLEVP)             - FIRST LEVEL OF LDBELO CONTAINING
!                                    AT LEAST ONE .TRUE.               (INPUT-C)
!        PRXP(KPROMA,0:KFLEV,NPPM) - HALF,FULL AND LN HALF,FULL LEVEL
!                                    PRESSURES (SEE PPINIT)            (INPUT)
!        PRXPD(KPROMA,0:KFLEV,NPPM)- 1./D(P) AND 1./D(LN(P))           (INPUT)
!        PQF(KPROMA,0:KFLEV)       - SPECIFIC HUMIDITY ON FULL INPUT
!                                    LEVELS.                           (INPUT)

!        PQPP(KPROMA,KLEVP)        - POST-PROCESSED SPECIFIC HUMIDITY  (OUTPUT)
!        PRXP5(KPROMA,0:KFLEV,NPPM)- HALF,FULL AND LN HALF,FULL LEVEL
!                                    PRESSURES (SEE PPINIT)            (INPUT-T)
!        PRXPD5(KPROMA,0:KFLEV,NPPM)- 1./D(P) AND 1./D(LN(P))          (INPUT-T)
!        PQF5(KPROMA,0:KFLEV)      - SPECIFIC HUMIDITY ON FULL INPUT
!                                    LEVELS.                           (INPUT-T)

!        IMPLICIT ARGUMENTS :  NONE.
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.  PPINTPAD - LINEAR INTERPOLATION
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        MATS HAMRUD *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 91-01-16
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



LOGICAL LDBELO(KPROMA,KLEVP)
LOGICAL LDBLOW(KLEVP)
INTEGER_M :: KLEVB(KPROMA,KLEVP,NPPM)
REAL_B :: PRPRES(KPROMA,KLEVP)
REAL_B :: PRXP(KPROMA,0:KFLEV,NPPM)
REAL_B :: PRXPD(KPROMA,0:KFLEV,NPPM)
REAL_B :: PQF(KPROMA,0:KFLEV)
REAL_B :: PQPP(KPROMA,KLEVP)
REAL_B :: PRXP5(KPROMA,0:KFLEV,NPPM)
REAL_B :: PRXPD5(KPROMA,0:KFLEV,NPPM)
REAL_B :: PQF5(KPROMA,0:KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ISLCT, JL, JLEVP

!     ------------------------------------------------------------------

!*       1.    POST-PROCESS SPECIFIC HUMIDITY.
!              -------------------------------

DO JL=KSTART,KPROF
  PQF5(JL,0)=PQF5(JL,1)
ENDDO

!*       1.3   EXTRAPOLATE  BELOW SURFACE.

DO JLEVP=KLOLEV,KLEVP
  IF(LDBLOW(JLEVP)) THEN
    DO JL=KSTART,KPROF
      IF(LDBELO(JL,JLEVP)) THEN
        PQF(JL,KFLEV)=PQF(JL,KFLEV)+PQPP(JL,JLEVP)
        PQPP(JL,JLEVP)=_ZERO_
      ENDIF
    ENDDO
  ENDIF
ENDDO


!*       1.2   INTERPOLATE SPECIFIC HUMIDITY.
ISLCT=2
CALL PPINTPAD(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,&
            &ISLCT,LDBELO,LDBLOW,PRPRES,PRXP,PRXPD,&
            &PQF,PQPP,PRXP5,PRXPD5,PQF5)

!*       1.1   PREPARE FOR EXTRAPOLATION ABOVE TOP
DO JL=KSTART,KPROF
  PQF(JL,1)=PQF(JL,1)+PQF(JL,0)
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE PPQAD
