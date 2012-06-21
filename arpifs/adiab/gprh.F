      SUBROUTINE GPRH(KPROMA,KSTART,KPROF,KFLEV
     &               ,PRHMAX,PRHMIN,PQ,PT,PRESF,PES,PRH)

!**** *GPRH* - COMPUTES ES AND RH FROM T AND Q

!     PURPOSE.  COMPUTES SATURATION VAPOUR PRESSURE AND RELATIVE
!     --------  HUMIDITY FROM TEMPERATURE AND SPECIFIC HUMIDITY.


!**   INTERFACE.
!     ----------
!        *CALL* *GPRH(..)*

!        EXPLICIT ARGUMENTS
!        --------------------

!        KPROMA               - HORIZONTAL DIMENSIONS.                 (INPUT)
!        KSTART               - START OF WORK                          (INPUT)
!        KPROF                - DEPTH OF WORK                          (INPUT)
!        KFLEV                - NUMBER OF MODEL LEVELS                 (INPUT)
!        PRHMAX               - MAXIMUM RELATIVE HUMIDITY              (INPUT)
!        PRHMIN               - MINIMUM RELATIVE HUMIDITY              (INPUT)
!        PQ(KPROMA,KFLEV)     - SPECIFIC HUMIDITY ON FULL MODEL LEVELS (INPUT)
!        PT(KPROMA,KFLEV)     - TEMPERATURE ON FULL MODEL LEVELS       (INPUT)
!        PRESF(KPROMA,KFLEV)  - MODEL FULL LEVEL PRESSURES             (INPUT)

!        PES(KPROMA,KFLEV)    - SATURATION PRESSURE                    (OUTPUT)
!        PRH(KPROMA,KFLEV)    - RELATIVE HUMIDITY                      (OUTPUT)


!        IMPLICIT ARGUMENTS :   PHYSICAL CONSTANTS FROM COMMONS YOMCST
!        --------------------   AND YOMPHY, FUNCTIONS FROM FCTTRM.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.     NONE.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        MATS HAMRUD AND PHILIPPE COURTIER  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 88-02-04
!     Per Unden : 1997-04-29  Use Tetens formula with new coefficients
!     ------------------------------------------------------------------

      USE YOMCST   , ONLY : RV       ,RCPV     ,RETV     ,RCW      ,
     &            RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,
     &            RBETW    ,RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,
     &            RALPD    ,RBETD    ,RGAMD
      USE YOMPHY   , ONLY : LNEIGE
      USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,
     &            R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,
     &            RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE
      USE YOMCT0B  , ONLY : LECMWF

      IMPLICIT LOGICAL (L)

      REAL PQ(KPROMA,KFLEV)
      REAL PT(KPROMA,KFLEV)
      REAL PRESF(KPROMA,KFLEV)
      REAL PES(KPROMA,KFLEV)
      REAL PRH(KPROMA,KFLEV)
!     ------------------------------------------------------------------

!*       0.    FUNCTIONS.
!              ----------
#include "fcttre.h"
#include "fcttrm.h"
!     ------------------------------------------------------------------

!*       1.    COMPUTES ES AND RH.
!              -------------------

      DO JLEV=1,KFLEV
        IF(LECMWF) THEN
          DO JL=KSTART,KPROF
            PES(JL,JLEV)=(RETV+1.)*FOEEWM(PT(JL,JLEV))
          ENDDO
        ELSE
          IF(LNEIGE) THEN
            DO JL=KSTART,KPROF
              ZDELTA=MAX(0.,SIGN(1.,RTT-PT(JL,JLEV)))
              PES(JL,JLEV)=FOEW(PT(JL,JLEV),ZDELTA)
            ENDDO
          ELSE
            DO JL=KSTART,KPROF
              ZDELTA=0.0
              PES(JL,JLEV)=FOEW(PT(JL,JLEV),ZDELTA)
            ENDDO
          ENDIF      
        ENDIF
        DO JL=KSTART,KPROF
          ZRH=(PRESF(JL,JLEV)*PQ(JL,JLEV)*(RETV+1.))
     &       /((1.+RETV*PQ(JL,JLEV))*PES(JL,JLEV))
          PRH(JL,JLEV)=MAX(PRHMIN,MIN(ZRH,PRHMAX))
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE GPRH
