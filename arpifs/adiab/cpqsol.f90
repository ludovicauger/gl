      SUBROUTINE CPQSOL(KPROMA,KSTART,KPROF
     &                 ,PRES,PTS0,PQS,PQSATS,PQSOL)


      USE YOMDIM   , ONLY : NFLEVG
      USE YOMCST   , ONLY : RV       ,RCPV     ,RETV     ,RCW      ,
     &            RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,
     &            RBETW    ,RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,
     &            RALPD    ,RBETD    ,RGAMD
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
      IMPLICIT LOGICAL (L)


!     ------------------------------------------------------------------

!*    INPUT.
      REAL PRES  (KPROMA,0:NFLEVG)
      REAL PTS0  (KPROMA)
      REAL PQS   (KPROMA)
      REAL PQSATS(KPROMA)
!     OUTPUT.
      REAL PQSOL (KPROMA)

#include "fcttrm.h"


      DO JROF=KSTART,KPROF

        ZHU=PQS(JROF)*(1.+RETV*PQSATS(JROF))/(PQSATS(JROF)*
     &   (1.+RETV*PQS(JROF)))

        IF (LNEIGE) THEN
          ZDELT0 = MAX(0.,SIGN(1.,RTT-PTS0(JROF)))
        ELSE
          ZDELT0 = 0.
        ENDIF

        ZES0 = FOEW(PTS0(JROF),ZDELT0)
        ZQSATS0=FOQS(ZES0/PRES(JROF,NFLEVG))
        PQSOL(JROF)=ZHU*ZQSATS0/(1.+RETV*ZQSATS0*(1.-ZHU))

      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CPQSOL
