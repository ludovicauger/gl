      SUBROUTINE GPRHAD(KPROMA,KSTART,KPROF,KFLEV
     &                 ,PRHMAX,PRHMIN,PQ,PT,PRESF,PES,PRH
     &                 ,PES5,PRESF5,PQ5,PT5)

!**** *GPRHAD* - COMPUTES ES AND RH FROM T AND Q - ADJOINT

!     PURPOSE.  COMPUTES SATURATION VAPOUR PRESSURE AND RELATIVE
!     --------  HUMIDITY FROM TEMPERATURE AND SPECIFIC HUMIDITY.


!**   INTERFACE.
!     ----------
!        *CALL* *GPRHAD(...

!        EXPLICIT ARGUMENTS
!        --------------------

!        KPROMA               - HORIZONTAL DIMENSIONS.                 (INPUT-C)
!        KSTART               - START OF WORK.                         (INPUT-C)
!        KPROF                - DEPTH OF WORK                          (INPUT-C)
!        KFLEV                - NUMBER OF MODEL LEVELS                 (INPUT-C)
!        PRHMAX               - MAXIMUM RELATIVE HUMIDITY              (INPUT-C)
!        PRHMIN               - MINIMUM RELATIVE HUMIDITY              (INPUT-C)
!        PQ(KPROMA,KFLEV)     - SPECIFIC HUMIDITY ON FULL MODEL LEVELS (INPUT)
!        PT(KPROMA,KFLEV)     - TEMPERATURE ON FULL MODEL LEVELS       (INPUT)
!        PRESF(KPROMA,KFLEV)  - MODEL FULL LEVEL PRESSURES             (INPUT)

!        PES(KPROMA,KFLEV)    - SATURATION PRESSURE                    (OUTPUT)
!        PRH(KPROMA,KFLEV)    - RELATIVE HUMIDITY                      (OUTPUT)
!        PES5(KPROMA,KFLEV)    - SATURATION PRESSURE                  (INPUT-T)
!        PQ5(KPROMA,KFLEV)     - SPECIFIC HUMIDITY ON FULL MODEL LEVELS(INPUT-T)
!        PT5(KPROMA,KFLEV)     - TEMPERATURE ON FULL MODEL LEVELS      (INPUT-T)
!        PRESF5(KPROMA,KFLEV)  - MODEL FULL LEVEL PRESSURES            (INPUT-T)


!        IMPLICIT ARGUMENTS :   PHYSICAL CONSTANTS FROM COMMONS YOMCST
!        --------------------   AND YOMPHY, FUNCTIONS FROM FCTTRM,FCTTRMTL.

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
!        MATS HAMRUD *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 91-01-10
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
      REAL PES5(KPROMA,KFLEV)
      REAL PQ5(KPROMA,KFLEV)
      REAL PT5(KPROMA,KFLEV)
      REAL PRESF5(KPROMA,KFLEV)
!     ------------------------------------------------------------------

!*       0.    FUNCTIONS.
!              ----------
#include "fcttrm.h"
#include "fcttrmad.h"
#include "fcttre.h"
#include "fcttread.h"
!     ------------------------------------------------------------------

!*       1.    COMPUTES ES AND RH.
!              -------------------

      DO JLEV=1,KFLEV
        DO JL=KSTART,KPROF
          ZRH5=(PRESF5(JL,JLEV)*PQ5(JL,JLEV)*(RETV+1.))
     &         /((1.+RETV*PQ5(JL,JLEV))*PES5(JL,JLEV))
          IF(ZRH5.GT.PRHMIN .AND. ZRH5.LT.PRHMAX) THEN
            ZRH=PRH(JL,JLEV)
          ELSE
            ZRH=0.0
          ENDIF
          PRH(JL,JLEV)=0.
          PRESF(JL,JLEV)=PRESF(JL,JLEV)+PQ5(JL,JLEV)*(RETV+1.)
     &                   /((1.+RETV*PQ5(JL,JLEV))*PES5(JL,JLEV))*ZRH
          PQ(JL,JLEV)=PQ(JL,JLEV)+(PRESF5(JL,JLEV)*(RETV+1.))
     &                /((1.+RETV*PQ5(JL,JLEV))*PES5(JL,JLEV))*ZRH
          PQ(JL,JLEV)=PQ(JL,JLEV)-(PRESF5(JL,JLEV)*PQ5(JL,JLEV)*
     &                            (RETV+1.))/
     &                ((1.+RETV*PQ5(JL,JLEV))*PES5(JL,JLEV))**2*RETV*
     &                PES5(JL,JLEV)*ZRH
          PES(JL,JLEV)=PES(JL,JLEV)-
     &                 (PRESF5(JL,JLEV)*PQ5(JL,JLEV)*(RETV+1.))/
     &                 ((1.+RETV*PQ5(JL,JLEV))*PES5(JL,JLEV))**2*
     &                 (1.+RETV*PQ5(JL,JLEV))*ZRH
        ENDDO
        IF(LECMWF) THEN
          DO JL=KSTART,KPROF
            ZDAL=PES(JL,JLEV)
            IF(PT5(JL,JLEV).LE.RTICE) ZDAL=0.
            IF(PT5(JL,JLEV).GE.RTWAT) ZDAL=0.
            IF( ( (PT5(JL,JLEV)-RTICE)/(RTWAT-RTICE) )**2 .GE. 1. ) THEN
              ZALFAAD=0.
            ELSE
              ZALFAAD=2.*(PT5(JL,JLEV)-RTICE)/(RTWAT-RTICE)**2*ZDAL
            ENDIF
            PT(JL,JLEV)=PT(JL,JLEV)+
     &                  (RETV+1.)*FOEEWMAD(PES(JL,JLEV),PT5(JL,JLEV),
     &                                     ZALFAAD)
          ENDDO
        ELSE
          IF(LNEIGE) THEN
            DO JL=KSTART,KPROF
              ZDELTA=MAX(0.,SIGN(1.,RTT-PT5(JL,JLEV)))
              PT(JL,JLEV)=PT(JL,JLEV)+
     &                  FOEWAD(PES(JL,JLEV),PT5(JL,JLEV),ZDELTA)
            ENDDO
          ELSE
            DO JL=KSTART,KPROF
              ZDELTA=0.0
              PT(JL,JLEV)=PT(JL,JLEV)+
     &                  FOEWAD(PES(JL,JLEV),PT5(JL,JLEV),ZDELTA)
            ENDDO
          ENDIF
        ENDIF
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE GPRHAD


