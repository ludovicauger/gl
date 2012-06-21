SUBROUTINE CPQTUV ( KPROMA, KSTART, KPROF, KFLEV, PDT,&
!  Variables 2D Input
           &PUT9 ,PVT9 ,PTT9 ,PGFL ,&
!  Variables 2D In/Out
           &PUT1 ,PVT1 ,PTT1 ,PGFLT1 )

!     ------------------------------------------------------------------
!     Update wind, temperature and GFL variables.
!     ------------------------------------------------------------------

!     INPUTS
!     ------
!       KPROMA : Horizontal dimension
!       KSTART : Start point
!       KPROF  : End point
!       KFLEV  : Number of levels
!       PDT    : Timestep for physics
!       PUT9   : t-dt U-wind.
!       PVT9   : t-dt V-wind.
!       PTT9   : t-dt temperature.
!       PGFL   : t-dt GFL variables. 

!     INPUT/OUTPUT
!     ------------
!       PUT1   : t+dt U-wind.
!       PVT1   : t+dt V-wind.
!       PTT1   : t+dt temperature.
!       PGFLT1 : t+dt GFL variables.

!     OUTPUTS
!     -------

#include "tsmbkind.h"

USE YOM_YGFL , ONLY : YGFL   ,YGFLC

IMPLICIT NONE

!  ------------------------------------------------------------

! * INPUT:
INTEGER_M,INTENT(IN) :: KPROMA
INTEGER_M,INTENT(IN) :: KSTART
INTEGER_M,INTENT(IN) :: KPROF
INTEGER_M,INTENT(IN) :: KFLEV
REAL_B,INTENT(IN) :: PDT
REAL_B,INTENT(IN) :: PUT9(KPROMA,KFLEV)
REAL_B,INTENT(IN) :: PVT9(KPROMA,KFLEV)
REAL_B,INTENT(IN) :: PTT9(KPROMA,KFLEV)
REAL_B,INTENT(IN) :: PGFL(KPROMA,KFLEV,YGFL%NDIM)

! * INPUT/OUTPUT:
REAL_B,INTENT(INOUT) :: PUT1(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PVT1(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PTT1(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PGFLT1(KPROMA,KFLEV,YGFL%NDIM1)

!  ------------------------------------------------------------

! * LOCAL INTEGER SCALARS:
INTEGER_M :: JLEV, JROF, JGFL

!  ------------------------------------------------------------

!*     1.    TIME STEPPING
!            -------------

DO JLEV = 1, KFLEV
  DO JROF = KSTART, KPROF
    PUT1(JROF,JLEV) = PUT9(JROF,JLEV) + PDT * PUT1(JROF,JLEV)
    PVT1(JROF,JLEV) = PVT9(JROF,JLEV) + PDT * PVT1(JROF,JLEV)
    PTT1(JROF,JLEV) = PTT9(JROF,JLEV) + PDT * PTT1(JROF,JLEV)
  ENDDO
ENDDO

DO JGFL=1,YGFL%NUMFLDS
  IF(YGFLC(JGFL)%LT1) THEN
    DO JLEV = 1, KFLEV
      DO JROF = KSTART, KPROF
        PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1) = PGFL(JROF,JLEV,YGFLC(JGFL)%MP9) + &
         &PDT * PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)
      ENDDO
    ENDDO
  ENDIF
ENDDO

RETURN
END SUBROUTINE CPQTUV


