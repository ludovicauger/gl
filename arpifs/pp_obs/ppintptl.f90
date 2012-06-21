SUBROUTINE PPINTPTL(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB &
                   &,KSLCT,LDBELO,LDBLOW,PRPRESC &
                   &,PRXP,PRXPD,PFLDI,PFLDO &
                   &,PRXP5,PRXPD5,PFLDI5)

!**** *PPINTPTL* - LINEARLY INTERPOLATE FIELDS TO GIVEN LEVEL - T.L.

!     PURPOSE.
!     --------
!           PERFORMS THE VERTICAL INTERPOLATION OF A FIELD TO A GIVEN
!       LEVEL. IMPLICITLY ALSO EXTRAPOLATES ABOVE TOP.


!**   INTERFACE.
!     ----------
!        *CALL* *PPINTPTL(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB
!                        ,KSLCT,LDBELO,LDBLOW,PRPRESC
!                        ,PRXP,PRXPD,PFLDI,PFLDO
!                        ,PRXP5,PRXPD5,PFLDI5)

!        EXPLICIT ARGUMENTS :
!        --------------------
!        KPROMA                    - HORIZONTAL DIMENSION.             (INPUT-C)
!        KSTART                    - START OF WORK.                    (INPUT-C)
!        KPROF                     - DEPTH OF WORK.                    (INPUT-C)
!        KFLEV                     - NUMBER OF INPUT PRESSURE LEVELS   (INPUT-C)
!        KLEVP                     - NUMBER OF OUTPUT PRESSURE LEVELS  (INPUT-C)
!        KLEVB(KPROMA,KLEVP,NPPM)  - INPUT LEVEL BELOW PRPRES          (INPUT-C)
!                                    (SEE PPFLEV)
!        KSLCT                     - 1:  FIELD GIVEN ON HALF LEVELS.
!                                        INTERPOLATE IN P
!                                  - 2:  FIELD GIVEN ON FULL LEVELS.
!                                        INTERPOLATE IN P
!                                  - 3:  FIELD GIVEN ON HALF LEVELS.
!                                        INTERPOLATE IN LN(P)
!                                  - 4:  FIELD GIVEN ON FULL LEVELS.
!                                        INTERPOLATE IN LN(P)          (INPUT-C)
!        LDBELO(KPROMA,KLEVP)      - .TRUE. IF PRESSURE IS UNDER
!                                     LOWEST  MODEL LEVEL              (INPUT-C)
!        LDBLOW(KLEVP)             - .TRUE. IF LDBELO( ,J) IS CONTAINING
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
!        PRXP5(KPROMA,0:KFLEV,NPPM)-HALF,FULL AND LN HALF,FULL LEVEL P.(INPUT-T)
!        PRXPD5(KPROMA,0:KFLEV,NPPM)- 1./D(P) AND 1./D(LN(P))          (INPUT-T)
!        PFLDI5(KPROMA,KLB:KFLEV) - MODEL LEVEL FIELD VALUES           (INPUT-T)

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
!        MATS HAMRUD AND PHILIPPE COURTIER  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 90-02-01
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
INTEGER_M :: KSLCT
INTEGER_M :: KSTART



INTEGER_M :: KLEVB(KPROMA,KLEVP,NPPM)
LOGICAL LDBELO(KPROMA,KLEVP),LDBLOW(KLEVP)
REAL_B :: PRPRESC(KPROMA,KLEVP)
REAL_B :: PFLDI(KPROMA,0:KFLEV), PFLDO(KPROMA,KLEVP)
REAL_B :: PRXP(KPROMA,0:KFLEV,NPPM),  PRXPD(KPROMA,0:KFLEV,NPPM)
REAL_B :: PRXP5(KPROMA,0:KFLEV,NPPM), PFLDI5(KPROMA,0:KFLEV)
REAL_B :: PRXPD5(KPROMA,0:KFLEV,NPPM)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IAB, IBL, JL, JLEVP

!     ------------------------------------------------------------------

!*       1.    LINEAR INTERPOLATION AND CONSTANT VALUE EXTRAPOLATION.
!              ------------------------------------------------------


!*       1.1   INTERPOLATE .
DO JLEVP=KLOLEV,KLEVP
  IF(LDBLOW(JLEVP)) THEN
    DO JL=KSTART,KPROF
      IF(.NOT.LDBELO(JL,JLEVP)) THEN
        IBL=KLEVB(JL,JLEVP,KSLCT)
        IAB=IBL-1
        PFLDO(JL,JLEVP)=PFLDI(JL,IAB)+(PFLDI(JL,IBL)-PFLDI(JL,&
         &IAB))*&
         &(PRPRESC(JL,JLEVP)-PRXP5(JL,IAB,KSLCT))*PRXPD5(JL,IAB,&
         &KSLCT)+&
         &(PFLDI5(JL,IBL)-PFLDI5(JL,IAB))*&
         &(-PRXP(JL,IAB,KSLCT))*PRXPD5(JL,IAB,KSLCT)+&
         &(PFLDI5(JL,IBL)-PFLDI5(JL,IAB))*&
         &(PRPRESC(JL,JLEVP)-PRXP5(JL,IAB,KSLCT))*PRXPD(JL,IAB,&
         &KSLCT)
      ENDIF
    ENDDO
  ELSE

    DO JL=KSTART,KPROF
      IBL=KLEVB(JL,JLEVP,KSLCT)
      IAB=IBL-1
      PFLDO(JL,JLEVP)=PFLDI(JL,IAB)+(PFLDI(JL,IBL)-PFLDI(JL,IAB))*&
       &(PRPRESC(JL,JLEVP)-PRXP5(JL,IAB,KSLCT))*PRXPD5(JL,IAB,&
       &KSLCT)+&
       &(PFLDI5(JL,IBL)-PFLDI5(JL,IAB))*&
       &(-PRXP(JL,IAB,KSLCT))*PRXPD5(JL,IAB,KSLCT)+&
       &(PFLDI5(JL,IBL)-PFLDI5(JL,IAB))*&
       &(PRPRESC(JL,JLEVP)-PRXP5(JL,IAB,KSLCT))*PRXPD(JL,IAB,KSLCT)
    ENDDO
  ENDIF
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE PPINTPTL
