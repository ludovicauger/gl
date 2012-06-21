SUBROUTINE GPEPT(KPROMA,KSTART,KPROF,KFLEV,PTETA,PTT0,PRPRESF,PTETAE)


#include "tsmbkind.h"

USE YOMCST   , ONLY : RV       ,RCPD     ,RCPV     ,RETV     ,&
            &RCW      ,RCS      ,RLVTT    ,RLSTT    ,RTT      ,&
            &RALPW    ,RBETW    ,RGAMW    ,RALPS    ,RBETS    ,&
            &RGAMS    ,RALPD    ,RBETD    ,RGAMD
USE YOMPHY   , ONLY : LNEIGE

#ifdef DOC

!**** *GPEPT*    Compute the equivalent potential temperature on model levels

!      PURPOSE.
!      --------
!           Computes the equivalent potential temperature on model levels

!**    INTERFACE.
!      ----------
!           *CALL* GPEPT( ... )

!           EXPLICITE ARGUMENTS.
!           --------------------
!           KPROMA      : horizontal dimension.                     (INPUT)
!           KSTART      : start of work.                            (INPUT)
!           KPROF       : depth of work.                            (INPUT)
!           KFLEV       : number of input pressure levels.          (INPUT)
!           PTETA       : teta                                      (INPUT)
!           PTT0        : model leval temperature                   (INPUT)
!           PRPRESF     : model leval pressure                      (INPUT)
!           PTETAE      : equivalent pot. temperature on model levels (OUTPUT)


!      EXTERNALS.
!      ----------
!          thermodynamic inline functions

!      AUTHOR.
!      -------
!           RYAD EL KHATIB and C. PERIARD  *METEO-FRANCE* 

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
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
REAL_B, INTENT(IN)  :: PTETA  (KPROMA,KFLEV)
REAL_B, INTENT(IN)  :: PRPRESF(KPROMA,KFLEV)

REAL_B, INTENT(OUT) :: PTETAE (KPROMA,KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF

!     LOCAL REAL SCALARS
REAL_B :: ZCPS, ZDELTA, ZES, ZESP, ZLH, ZQS


#include "fcttrm.h"

!     ------------------------------------------------------------------


!*       1.COMPUTE POTENTIAL EQUIVALENT TEMPERATURE ON MODEL LEVELS
!          --------------------------------------------------------

DO JLEV = 1, KFLEV
  DO JROF = KSTART, KPROF

    IF (LNEIGE) THEN
      ZDELTA = MAX(_ZERO_,SIGN(_ONE_,RTT - PTT0(JROF,JLEV) ))
    ELSE
      ZDELTA = _ZERO_
    ENDIF
    ZES = FOEW( PTT0(JROF,JLEV),ZDELTA )
    ZESP = ZES/PRPRESF(JROF,JLEV)
    ZQS = FOQS( ZESP )
    ZLH = FOLH( PTT0(JROF,JLEV), ZDELTA )
    ZCPS = RCPD*(_ONE_-ZQS) + RCPV*ZQS
    PTETAE(JROF,JLEV) = PTETA(JROF,JLEV)*&
     &EXP( ZLH*ZQS/( ZCPS*PTT0(JROF,JLEV) ) )

  ENDDO
ENDDO

!     -----------------------------------------------------------------

RETURN
END SUBROUTINE GPEPT
