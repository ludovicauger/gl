SUBROUTINE BOB(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV &
              &,KLEVB,PRPRES,LDBELO,LDBLOW &
              &,PRXP,PRXPD,PBH,PBPP)

!**** *BOB* - B-coefficients interpolated to OBservations' pressures

!     PURPOSE.
!     --------
!           B-coefficients of the model are interpolated to the levels of
!       the output system.

!**   INTERFACE.
!     ----------
!        *CALL* *BOB(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV
!    1              ,KLEVB,PRPRES,LDBELO,LDBLOW
!    2              ,PRXP,PRXPD,PBH,PBPP)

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
!        PRPRES(KPROMA,KLEVP)      - POST PROCESS LEVEL PRESSURES       (INPUT_C)
!        LDBELO(KPROMA,KLEVP)      - .TRUE. IF PRESSURE IS UNDER
!                                     LOWEST (FULL) MODEL LEVEL        (INPUT-C)
!        LDBLOW(KLEVP)             - .TRUE. IF LDBELO(J) IS CONTAINING
!                                    AT LEAST ONE .TRUE.               (INPUT-C)
!        PRXP(KPROMA,0:KFLEV,NPPM) - HALF,FULL AND LN HALF,FULL LEVEL
!                                    PRESSURES (SEE PPINIT)            (INPUT)
!        PRXPD(KPROMA,0:KFLEV,NPPM)- 1./D(P) AND 1./D(LN(P))           (INPUT)
!        PBH(KPROMA,0:KFLEV)       - B - COEFFICIENTS  ON HALF INPUT
!                                    LEVELS.                           (INPUT)

!        PBPP(KPROMA,KLEVP)        - POST-PROCESSED B - COEFFICIENTS   (OUTPUT)

!        IMPLICIT ARGUMENTS :  NONE.
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.  PPINTP - LINEAR INTERPOLATION
!     ----------

!     REFERENCE.
!     ----------
!        ARPEGE/ALADIN Documentation.

!     AUTHOR.
!     -------
!        RADMILA BUBNOVA *GMAP/COMPAS - STAGE MICECO*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 92-09-16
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
REAL_B :: PBH(KPROMA,0:KFLEV)
REAL_B :: PBPP(KPROMA,KLEVP)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ISLCT, JL, JLEVP

!     ------------------------------------------------------------------

!*       1.    POST-PROCESS  B - COEFFICIENTS.
!              -------------------------------


!*       1.1   INTERPOLATE B COEFFICIENTS.
ISLCT=1
CALL PPINTP(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,&
            &KLEVB,ISLCT,&
            &LDBELO,LDBLOW,PRPRES,PRXP,PRXPD,&
            &PBH,PBPP)

!*       1.2   EXTRAPOLATE  BELOW SURFACE.

DO JLEVP=KLOLEV,KLEVP
  IF (LDBLOW(JLEVP)) THEN
    DO JL=KSTART,KPROF
      IF(LDBELO(JL,JLEVP)) THEN
        PBPP(JL,JLEVP)=_ONE_
      ENDIF
    ENDDO
  ENDIF
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE BOB
