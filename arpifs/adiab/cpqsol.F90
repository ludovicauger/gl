SUBROUTINE CPQSOL(KPROMA,KSTART,KPROF,PRES,PTS0,PQS,PQSATS,PQSOL)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG
USE YOMCST   , ONLY : RV       ,RCPV     ,RETV     ,RCW      ,&
            &RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,&
            &RBETW    ,RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,&
            &RALPD    ,RBETD    ,RGAMD
USE YOMPHY   , ONLY : LNEIGE

#ifdef DOC

!**** *CPQSOL* - computation of the surface specific humidity.

!     Purpose.
!     --------
!           Computes the surface specific humidity necessary to compute
!           the vertical advection of humidity in the case "delta m = 1".
!           Assumes that the relative humidity is constant between the
!           layer number NFLEVG and the ground.

!**   Interface.
!     ----------
!        *CALL* *CPQSOL(KPROMA,KSTART,KPROF
!                      ,PRES,PTS0,PQS,PQSATS,PQSOL)

!        Explicit arguments :
!        --------------------
!          KPROMA  - horizontal dimension.                   (input)
!          KSTART  - first element of work.                  (input)
!          KPROF   - depth of work.                          (input)
!          PRES    - pressure on an interlayer.              (input)
!          PTS0    - surface temperature.                    (input)
!          PQS     - initial surface specific humidity,
!                    output of t-dt physics.                 (input)
!          PQSATS  - initial surface saturated specific
!                    humidity, output of t-dt physics.       (input)
!          PQSOL   - final surface specific humidity.        (output)

!        Implicit arguments : none.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ARPEGE documentation

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : K. YESSAD (after CPDYN), 11 DEC 1992.
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART




!     ------------------------------------------------------------------

!*    INPUT.
REAL_B :: PRES  (KPROMA,0:NFLEVG)
REAL_B :: PTS0  (KPROMA)
REAL_B :: PQS   (KPROMA)
REAL_B :: PQSATS(KPROMA)
!     OUTPUT.
REAL_B :: PQSOL (KPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JROF

!     LOCAL REAL SCALARS
REAL_B :: ZDELT0, ZES0, ZHU, ZQSATS0


#include "fcttrm.h"


DO JROF=KSTART,KPROF

  ZHU=PQS(JROF)*(_ONE_+RETV*PQSATS(JROF))/(PQSATS(JROF)*&
   &(_ONE_+RETV*PQS(JROF)))

  IF (LNEIGE) THEN
    ZDELT0 = MAX(_ZERO_,SIGN(_ONE_,RTT-PTS0(JROF)))
  ELSE
    ZDELT0 = _ZERO_
  ENDIF

  ZES0 = FOEW(PTS0(JROF),ZDELT0)
  ZQSATS0=FOQS(ZES0/PRES(JROF,NFLEVG))
  PQSOL(JROF)=ZHU*ZQSATS0/(_ONE_+RETV*ZQSATS0*(_ONE_-ZHU))

ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CPQSOL
