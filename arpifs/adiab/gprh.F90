SUBROUTINE GPRH(LDWMORH,KPROMA,KSTART,KPROF,KFLEV,&
               &PRHMAX,PRHMIN,PQ,PT,PRESF,PES,PRH)

!**** *GPRH* - COMPUTES ES AND RH FROM T AND Q

!     PURPOSE.  COMPUTES SATURATION VAPOUR PRESSURE AND RELATIVE
!     --------  HUMIDITY FROM TEMPERATURE AND SPECIFIC HUMIDITY.


!**   INTERFACE.
!     ----------
!        *CALL* *GPRH(..)*

!        EXPLICIT ARGUMENTS
!        --------------------

!        LDWMORH              - WMO CONSIDER WATER PHASE ONLY          (INPUT)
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
!     E. Andersson  99-08-17  and Pedro, WMO consider water phase only.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCST   , ONLY : RV       ,RCPV     ,RETV     ,RCW      ,&
            &RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,&
            &RBETW    ,RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,&
            &RALPD    ,RBETD    ,RGAMD
USE YOMPHY   , ONLY : LNEIGE
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
            &R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,&
            &RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE ,&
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

!     LOCAL INTEGER SCALARS
INTEGER_M :: JL, JLEV

!     LOCAL REAL SCALARS
REAL_B :: RTICECU, ZDELTA, ZRH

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
    IF(LDWMORH) THEN
      DO JL=KSTART,KPROF
        PES(JL,JLEV)=(RETV+_ONE_)*FOEEWMO(PT(JL,JLEV))
      ENDDO
    ELSE
      DO JL=KSTART,KPROF
        PES(JL,JLEV)=(RETV+_ONE_)*FOEEWM(PT(JL,JLEV))
      ENDDO
    ENDIF
  ELSE
    IF(LNEIGE) THEN
      DO JL=KSTART,KPROF
        ZDELTA=MAX(_ZERO_,SIGN(_ONE_,RTT-PT(JL,JLEV)))
        PES(JL,JLEV)=FOEW(PT(JL,JLEV),ZDELTA)
      ENDDO
    ELSE
      DO JL=KSTART,KPROF
        ZDELTA=_ZERO_
        PES(JL,JLEV)=FOEW(PT(JL,JLEV),ZDELTA)
      ENDDO
    ENDIF
  ENDIF
  DO JL=KSTART,KPROF
    ZRH=(PRESF(JL,JLEV)*PQ(JL,JLEV)*(RETV+_ONE_))&
     &/((_ONE_+RETV*PQ(JL,JLEV))*PES(JL,JLEV))
    PRH(JL,JLEV)=MAX(PRHMIN,MIN(ZRH,PRHMAX))
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPRH
