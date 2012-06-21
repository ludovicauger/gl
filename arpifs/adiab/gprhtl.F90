SUBROUTINE GPRHTL(LDWMORH,KPROMA,KSTART,KPROF,KFLEV &
                 &,PRHMAX,PRHMIN,PQ,PT,PRESF,PES,PRH &
                 &,PES5,PRESF5,PQ5,PT5)

!**** *GPRHTL* - COMPUTES ES AND RH FROM T AND Q - TANGENT LINEAR

!     PURPOSE.  COMPUTES SATURATION VAPOUR PRESSURE AND RELATIVE
!     --------  HUMIDITY FROM TEMPERATURE AND SPECIFIC HUMIDITY.


!**   INTERFACE.
!     ----------
!        *CALL* *GPRHTL(...

!        EXPLICIT ARGUMENTS
!        --------------------

!        LDWMORH              - WMO CONSIDER WATER PHASE ONLY          (INPUT-C)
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

!        PES5(KPROMA,KFLEV)    - SATURATION PRESSURE                   (INPUT-T)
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
!     Per Unden : 1997-04-29  Use Tetens formula with new coefficients

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 91-01-10
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCST   , ONLY : RV       ,RCPV     ,RETV     ,RCW      ,&
            &RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,&
            &RBETW    ,RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,&
            &RALPD    ,RBETD    ,RGAMD
USE YOMPHY   , ONLY : LNEIGE
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
            &R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,&
            &RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE    ,RTICECU ,&
            &RTWAT_RTICE_R      ,RTWAT_RTICECU_R
USE YOMCT0B  , ONLY : LECMWF


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART

!     DUMMY REAL SCALARS
REAL_B :: PRHMAX
REAL_B :: PRHMIN

LOGICAL :: LDWMORH

REAL_B :: PQ(KPROMA,KFLEV)
REAL_B :: PT(KPROMA,KFLEV)
REAL_B :: PRESF(KPROMA,KFLEV)
REAL_B :: PES(KPROMA,KFLEV)
REAL_B :: PRH(KPROMA,KFLEV)
REAL_B :: PES5(KPROMA,KFLEV)
REAL_B :: PQ5(KPROMA,KFLEV)
REAL_B :: PT5(KPROMA,KFLEV)
REAL_B :: PRESF5(KPROMA,KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JL, JLEV

!     LOCAL REAL SCALARS
REAL_B :: ZALFATL, ZDELTA, ZDPT, ZRH, ZRH5

!     ------------------------------------------------------------------

!*       0.    FUNCTIONS.
!              ----------
#include "fcttrm.h"
#include "fcttrmtl.h"
#include "fcttre.h"
#include "fcttretl.h"
!     ------------------------------------------------------------------

!*       1.    COMPUTES ES AND RH.
!              -------------------

DO JLEV=1,KFLEV
  IF(LECMWF) THEN
    IF(LDWMORH) THEN
      DO JL=KSTART,KPROF
        PES(JL,JLEV)=(RETV+_ONE_)*FOEEWMOTL(PT(JL,JLEV),PT5(JL,JLEV))
      ENDDO
    ELSE
      DO JL=KSTART,KPROF
        ZDPT=PT(JL,JLEV)
        IF(PT5(JL,JLEV) >= RTWAT) ZDPT=_ZERO_
        IF(PT5(JL,JLEV) <= RTICE) ZDPT=_ZERO_
        IF( ( (PT5(JL,JLEV)-RTICE)*RTWAT_RTICE_R )**2  >=  _ONE_ ) THEN
          ZALFATL=_ZERO_
        ELSE
          ZALFATL=_TWO_*(PT5(JL,JLEV)-RTICE)*RTWAT_RTICE_R**2*ZDPT
        ENDIF
        PES(JL,JLEV)=(RETV+_ONE_)*FOEEWMTL(PT(JL,JLEV),PT5(JL,JLEV),ZALFATL)
      ENDDO
    ENDIF
  ELSE
    IF(LNEIGE) THEN
      DO JL=KSTART,KPROF
        ZDELTA=MAX(_ZERO_,SIGN(_ONE_,RTT-PT5(JL,JLEV)))
        PES(JL,JLEV)=FOEWTL(PT(JL,JLEV),PT5(JL,JLEV),ZDELTA)
      ENDDO
    ELSE
      DO JL=KSTART,KPROF
        ZDELTA=_ZERO_
        PES(JL,JLEV)=FOEWTL(PT(JL,JLEV),PT5(JL,JLEV),ZDELTA)
      ENDDO
    ENDIF
  ENDIF
  DO JL=KSTART,KPROF
    ZRH5=(PRESF5(JL,JLEV)*PQ5(JL,JLEV)*(RETV+_ONE_))&
     &/((_ONE_+RETV*PQ5(JL,JLEV))*PES5(JL,JLEV))
    ZRH=PRESF(JL,JLEV)*PQ5(JL,JLEV)*(RETV+_ONE_)&
     &/((_ONE_+RETV*PQ5(JL,JLEV))*PES5(JL,JLEV))&
     &+(PRESF5(JL,JLEV)*PQ(JL,JLEV)*(RETV+_ONE_))&
     &/((_ONE_+RETV*PQ5(JL,JLEV))*PES5(JL,JLEV))&
     &-(PRESF5(JL,JLEV)*PQ5(JL,JLEV)*(RETV+_ONE_))&
     &/((_ONE_+RETV*PQ5(JL,JLEV))*PES5(JL,JLEV))**2*RETV*&
     &PES5(JL,JLEV)*PQ(JL,JLEV)&
     &-(PRESF5(JL,JLEV)*PQ5(JL,JLEV)*(RETV+_ONE_))&
     &/((_ONE_+RETV*PQ5(JL,JLEV))*PES5(JL,JLEV))**2 &
     &*(_ONE_+RETV*PQ5(JL,JLEV))*PES(JL,JLEV)
    IF(ZRH5 > PRHMIN .AND. ZRH5 < PRHMAX) THEN
      PRH(JL,JLEV)=ZRH
    ELSE
      PRH(JL,JLEV)=_ZERO_
    ENDIF
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPRHTL


