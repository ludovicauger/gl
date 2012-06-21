SUBROUTINE PP2DINT(KPROMA,KSTART,KPROF,KFLEV,&
                  &KLEVP,KLOLEV,KHILEV,&
                  &KLEVB,KSLCT,&
                  &LDBELO,LDBLOW,PRPRESC,PRXP,PRXPD,&
                  &PFLDI,PFLDO)

!**** *PP2DINT* - LINEARLY INTERPOLATE FIELDS TO GIVEN LEVEL
!               WITH LINEAR EXTRAPOLATION AT TOP AND SURFACE VALUE AT
!               BOTTOM

!     PURPOSE.
!     --------
!           PERFORMS THE VERTICAL LINEAR INTERPOLATION OF A FIELD
!           TO A GIVEN LEVEL.
!           IMPLICITLY ALSO EXTRAPOLATES ABOVE THE TOP MODEL LEVEL.

!**   INTERFACE.
!     ----------
!        *CALL* *PP2DINT(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,
!                       KLEVB,KSLCT,
!                       LDBELO,LDBLOW,PRPRESC,PRXP,PRXPD,
!                       PFLDI,PFLDO)

!        EXPLICIT ARGUMENTS :
!        --------------------

!        KPROMA                    - HORIZONTAL DIMENSION.             (INPUT-C)
!        KSTART                    - START OF WORK.                    (INPUT-C)
!        KPROF                     - DEPTH OF WORK.                    (INPUT-C)
!        KFLEV                     - NUMBER OF INPUT PRESSURE LEVELS   (INPUT-C)
!        KLEVB(KPROMA,KLEVP,NPPM)  - INPUT LEVEL BELOW PRPRES          (INPUT-C)
!        KLOLEV                    - BEGINING FOR THE INTERPOLATION    (INPUT-C)
!        KHILEV                    - END FOR INTERPOLATION            (INPUT)
!        KLEVB(KPROMA,KLEVP,3)     - INPUT LEVEL BELOW PRPRES           (INPUT-C
!                                    (SEE PPFLEV)
!        KSLCT                     - 1:  FIELD GIVEN ON HALF LEVELS.
!                                        INTERPOLATE IN P
!                                  - 2:  FIELD GIVEN ON FULL LEVELS.
!                                        INTERPOLATE IN P
!                                  - 3:  FIELD GIVEN ON HALF LEVELS.
!                                        INTERPOLATE IN LN(P)          (INPUT-C)
!                                  - 4:  FIELD GIVEN ON FULL LEVELS.
!                                        INTERPOLATE IN LN(P)
!        LDBELO(KPROMA,KLEVP)      - .TRUE. IF PRESSURE IS UNDER
!                                     LOWEST  MODEL LEVEL              (INPUT-C)
!        LDBLOW(KLEVP)             - .TRUE. IF LDBELO IS   CONTAINING
!                                    AT LEAST ONE .TRUE.               (INPUT-C)
!        PRPRESC(KPROMA,KLEVP)      - POST-PROCESSING LEVEL
!                                    PRESSURES:
!                                    IF KVINT=1 OR KVINT = 2:
!                                     PRESSURE
!                                    IF KVINT=3:
!                                     LN PRESSURE                      (INPUT-C)
!        PRXP(KPROMA,0:KFLEV,NPPM) - HALF,FULL AND LN HALF,FULL LEVEL
!                                    PRESSURES (SEE PPINIT)            (INPUT)
!        PRXPD(KPROMA,0:KFLEV,NPPM)- 1./D(P) AND 1./D(LN(P))           (INPUT)
!        PFLDI(KPROMA,KLB:KFLEV)   - MODEL LEVEL FIELD VALUES          (INPUT)

!        PFLDO(KPROMA,KLEVP)       - INTERPOLATED FIELD VALUES         (OUTPUT)

!        IMPLICIT ARGUMENTS :  NONE.
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.  NONE.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        C. PERIARD A. JOLY, based on PPINTP

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 27/5/92
!        Modified : 95-11-13 R. El Khatib (cleanings)
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NPPM


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KHILEV
INTEGER_M :: KLEVP
INTEGER_M :: KLOLEV
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSLCT
INTEGER_M :: KSTART



INTEGER_M :: KLEVB(KPROMA,KLEVP,NPPM)
LOGICAL LDBELO(KPROMA,KLEVP)
LOGICAL LDBLOW(KLEVP)
REAL_B :: PRPRESC(KPROMA,KLEVP)
REAL_B :: PRXP(KPROMA,0:KFLEV,NPPM)
REAL_B :: PRXPD(KPROMA,0:KFLEV,NPPM)
REAL_B :: PFLDI(KPROMA,0:KFLEV)
REAL_B :: PFLDO(KPROMA,KLEVP)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IAB, IBL, JL, JLEVP

!     ------------------------------------------------------------------

!*       1.    LINEAR INTERPOLATION AND UPWARD EXTRAPOLATION.
!              ----------------------------------------------


!*       1.1   INTERPOLATE .
DO JLEVP=KLOLEV,KHILEV
  IF (.NOT.LDBLOW(JLEVP)) THEN
    DO JL=KSTART,KPROF
      IBL=MAX(2,KLEVB(JL,JLEVP,KSLCT))
      IAB=IBL-1
      PFLDO(JL,JLEVP)=PFLDI(JL,IAB)+(PFLDI(JL,IBL)-PFLDI(JL,IAB))*&
       &(PRPRESC(JL,JLEVP)-PRXP(JL,IAB,KSLCT))*PRXPD(JL,IAB,KSLCT)
    ENDDO
  ELSE
    DO JL=KSTART,KPROF
      IF (LDBELO(JL,JLEVP)) THEN
        PFLDO(JL,JLEVP) = PFLDI(JL,KFLEV)
      ELSE
        IBL=MAX(2,KLEVB(JL,JLEVP,KSLCT))
        IAB=IBL-1
        PFLDO(JL,JLEVP)=PFLDI(JL,IAB)+(PFLDI(JL,IBL)-PFLDI(JL,&
         &IAB))*&
         &(PRPRESC(JL,JLEVP)-PRXP(JL,IAB,KSLCT))*PRXPD(JL,IAB,&
         &KSLCT)
      ENDIF
    ENDDO
  ENDIF
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE PP2DINT
