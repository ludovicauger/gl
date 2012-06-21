SUBROUTINE CTSTAR(KPROMA,KSTART,KPROF,PTB,PRESBH,PRESBF,POROG,PTSTAR,PT0)

!**** *CTSTAR* - COMPUTES STANDARD SURFACE TEMPERATURE
!                              AND SURFACE TEMPERATURE.

!     PURPOSE.
!     --------
!           COMPUTES THE STANDARD SURFACE TEMPERATURE AND THE SURFACE
!           TEMPERATURE TO BE USED FOR EXTRAPOLATIONS OF TEMPERATURE
!           AND GEOPOTENTIEL.

!**   INTERFACE.
!     ----------
!        *CALL* *CTSTAR(..)*

!        EXPLICIT ARGUMENTS
!        --------------------

!        KPROMA         - HORIZONTAL DIMENSIONS.             (INPUT)
!        KSTART         - START OF WORK                      (INPUT)
!        KPROF          - DEPTH OF WORK                      (INPUT)
!        PTB(KPROMA)    - TEMPERATURE AT NFLEVG-1             (INPUT)
!        PRESBH(KPROMA) - LOWEST MODEL HALF LEVEL PRESSURES  (INPUT)
!        PRESBF(KPROMA) - PRESSURE AT NFLEVG-1                (INPUT)
!        POROG(KPROMA)  - MODEL ORGRAPHY                     (INPUT)

!        PTSTAR(KPROMA) - SURFACE TEMPERATURE                (OUTPUT)
!        PT0(KPROMA)    - STANDARD SURFACE TEMPERATURE       (OUTPUT)

!        IMPLICIT ARGUMENTS :    CONSTANTS FROM YOMSTA,YOMCST.
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.   NONE.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        MATS HAMRUD AND PHILIPPE COURTIER  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 89-05-02
!      Modification : 93-06-01 M.Hamrud (Comment only, now T from NFLEVG-1)
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCST   , ONLY : RG       ,RD
USE YOMSTA   , ONLY : RDTDZ1


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART


REAL_B :: PTB(KPROMA)
REAL_B :: PRESBH(KPROMA)
REAL_B :: PRESBF(KPROMA)
REAL_B :: POROG(KPROMA)
REAL_B :: PTSTAR(KPROMA)
REAL_B :: PT0(KPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JL

!     LOCAL REAL SCALARS
REAL_B :: ZALPHA, ZDTDZSG


!     ------------------------------------------------------------------

!*       1.    COMPUTES SURFACE TEMPERATURE
!*             THEN STANDARD SURFACE TEMPERATURE.


ZDTDZSG=-RDTDZ1/RG
ZALPHA=ZDTDZSG*RD
DO JL=KSTART,KPROF
  PTSTAR(JL)=PTB(JL)*(_ONE_+ZALPHA*(PRESBH(JL)/PRESBF(JL)-_ONE_))
  PT0(JL)=PTSTAR(JL)+ZDTDZSG*POROG(JL)
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CTSTAR
