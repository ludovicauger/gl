SUBROUTINE GPIET(KPROMA,KSTART,KPROF,KFLEV,PQT0,PTT0,PCP,PRPRESF,PTETAE)


#include "tsmbkind.h"

USE YOMCST   , ONLY :  RD       ,RV       ,RCPD     ,RCPV     ,RETV     ,&
            &RCW      ,RCS      ,RLVTT    ,RLSTT    ,RTT      ,RATM     ,&
            &RALPW    ,RBETW    ,RGAMW    ,RALPS    ,RBETS    ,&
            &RGAMS    ,RALPD    ,RBETD    ,RGAMD
USE YOMPHY   , ONLY : LNEIGE

#ifdef DOC

!**** *GPIET*    Compute the virtual potential temperature on model levels

!      PURPOSE.
!      --------
!           Computes the virtual potential temperature on model levels

!**    INTERFACE.
!      ----------
!           *CALL* GPIET( ... )

!           EXPLICITE ARGUMENTS.
!           --------------------
!           KPROMA      : horizontal dimension.                     (INPUT)
!           KSTART      : start of work.                            (INPUT)
!           KPROF       : depth of work.                            (INPUT)
!           KFLEV       : number of input pressure levels.          (INPUT)
!           PQT0        : model level specific humidity             (INPUT)
!           PTT0        : model level temperature                   (INPUT)
!           PCP         : model level Cp                            (INPUT)
!           PRPRESF     : model level pressure                      (INPUT)
!           PTETAE      : izo. equiv. pot. temp. on model levels    (OUTPUT)


!      EXTERNALS.
!      ----------
!          thermodynamic inline functions

!      AUTHOR.
!      -------
!           FILIP VANA  * LACE *

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 02-03-19
!     -----------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART


!     ------------------------------------------------------------------

REAL_B, INTENT(IN)  :: PTT0   (KPROMA,KFLEV)
REAL_B, INTENT(IN)  :: PQT0   (KPROMA,KFLEV)
REAL_B, INTENT(IN)  :: PCP    (KPROMA,KFLEV)
REAL_B, INTENT(IN)  :: PRPRESF(KPROMA,KFLEV)

REAL_B, INTENT(OUT) :: PTETAE (KPROMA,KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF

!     LOCAL REAL SCALARS
REAL_B :: ZDELTA, ZLH
REAL_B :: ZUSRATM, ZEXP


#include "fcttrm.h"

!     ------------------------------------------------------------------


!*       1.COMPUTE VIRTUAL POTENTIAL TEMPERATURE ON MODEL LEVELS
!          --------------------------------------------------------

ZUSRATM=_ONE_/RATM
ZEXP=-RD/RCPD

DO JLEV = 1, KFLEV
  DO JROF = KSTART, KPROF

    IF (LNEIGE) THEN
      ZDELTA = MAX(_ZERO_,SIGN(_ONE_,RTT - PTT0(JROF,JLEV) ))
    ELSE
      ZDELTA = _ZERO_
    ENDIF
    ZLH = FOLH( PTT0(JROF,JLEV), ZDELTA )

    PTETAE(JROF,JLEV) = (PTT0(JROF,JLEV) +&
     &(ZLH*PQT0(JROF,JLEV))/PCP(JROF,JLEV) )*&
     &(PRPRESF(JROF,JLEV)*ZUSRATM)**(ZEXP)

  ENDDO
ENDDO

!     -----------------------------------------------------------------

RETURN
END SUBROUTINE GPIET
