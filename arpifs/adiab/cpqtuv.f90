SUBROUTINE CPQTUV ( KPROMA, KSTART, KPROF, KFLEV, PDT,&
!  Variables 2D Input
           &PUT9 ,PVT9 ,PTT9 ,PQT9 ,PO3T9 ,PLT9 ,PIT9 ,PAT9 ,&
!  Variables 2D In/Out
           &PUT1 ,PVT1 ,PTT1 ,PQT1 ,PO3T1 ,PLT1 ,PIT1 ,PAT1 )

!     ------------------------------------------------------------------
!     Update temperature, humidity, wind, ozone and cloudvariables
!     ------------------------------------------------------------------

!     INPUTS
!     ------
!       KPROMA : Horisontal dimension
!       KSTART : Start point
!       KPROF  : End point
!       KFLEV  : Number of levels
!       PDT    : Timestep for physics

!     OUTPUTS
!     -------



#include "tsmbkind.h"

USE YOMDIM   , ONLY : LGPO3    ,LGPL     ,LGPI     ,LGPA     ,LSPO3


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART

!     DUMMY REAL SCALARS
REAL_B :: PDT




REAL_B :: PUT9(KPROMA,KFLEV) ,PVT9(KPROMA,KFLEV),&
     &PTT9(KPROMA,KFLEV) ,PQT9(KPROMA,KFLEV),&
     &PO3T9(KPROMA,KFLEV),PLT9(KPROMA,KFLEV), &
     &PIT9(KPROMA,KFLEV) ,PAT9(KPROMA,KFLEV)
REAL_B :: PUT1(KPROMA,KFLEV) ,PVT1(KPROMA,KFLEV),&
     &PTT1(KPROMA,KFLEV) ,PQT1(KPROMA,KFLEV),&
     &PO3T1(KPROMA,KFLEV),PLT1(KPROMA,KFLEV), &
     &PIT1(KPROMA,KFLEV) ,PAT1(KPROMA,KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF


!  ------------------------------------------------------------

!*     1.    TIME STEPPING
!            -------------

DO JLEV = 1, KFLEV
  DO JROF = KSTART, KPROF
    PUT1(JROF,JLEV) = PUT9(JROF,JLEV) + PDT * PUT1(JROF,JLEV)
    PVT1(JROF,JLEV) = PVT9(JROF,JLEV) + PDT * PVT1(JROF,JLEV)
    PQT1(JROF,JLEV) = PQT9(JROF,JLEV) + PDT * PQT1(JROF,JLEV)
    PTT1(JROF,JLEV) = PTT9(JROF,JLEV) + PDT * PTT1(JROF,JLEV)
    IF(LGPO3.OR.LSPO3) THEN
      PO3T1(JROF,JLEV)= PO3T9(JROF,JLEV) + PDT*PO3T1(JROF,JLEV)
    ENDIF
    IF(LGPL) THEN
      PLT1(JROF,JLEV) = PLT9(JROF,JLEV) + PDT * PLT1(JROF,JLEV)
    ENDIF
    IF(LGPI) THEN
      PIT1(JROF,JLEV) = PIT9(JROF,JLEV) + PDT * PIT1(JROF,JLEV)
    ENDIF
    IF(LGPA) THEN
      PAT1(JROF,JLEV) = PAT9(JROF,JLEV) + PDT * PAT1(JROF,JLEV)
    ENDIF
  ENDDO
ENDDO

RETURN
END SUBROUTINE CPQTUV


