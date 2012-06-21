SUBROUTINE TSLVSTST(KSTART,KSTOP,PSTEP,KNOTSLOTS,KTSLVSTST)


!**** *TSLVSTST* - FINDS OUT RELATIONSHIP BETWEEN TIMESLOT AND TIMESTEP
!                  (3D/4D VAR)

!     Purpose.
!     --------
!     TIMESLOT VS TIMESTEP

!**   Interface.
!     ----------
!        *CALL* *CNT4AD

!        Explicit arguments :
!        --------------------
!        KSTART    : START OF ANAL. PERIOD (IN TERMS OF TIME STEPS)
!        KSTOP     : END OF ANAL. PERIOD (IN TERMS OF TIME STEPS)
!        PSTEP     : TIMESTEP
!        KNOTSLOTS : TOTAL NO. OF TIMESLOTS
!        KTSLVSTST : TIMESLOTS VS TIMESTEPS

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        DRASKO VASILJEVIC *ECMWF*

!     Modifications.
!     --------------
!        Original : 01-04-20
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KSTART, KSTOP, KNOTSLOTS

!     DUMMY INTEGER ARRAYS
INTEGER_M :: KTSLVSTST(KNOTSLOTS)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JTSL, JTST

!     DUMMY REAL SCALARS
REAL_B :: PSTEP

!     LOCAL REAL SCALARS
REAL_B :: ZANPER, ZTSLOT, ZMIN

!     LOCAL REAL ARRAYS
REAL_B :: ZTSTTS(KNOTSLOTS,0:KSTOP), ZMIDT(KNOTSLOTS)


!      -----------------------------------------------------------


!*       1.    Check observation time.
!              -----------------------


!*       1.1   Preset

ZANPER = (KSTOP-KSTART) * PSTEP
ZTSLOT = ZANPER / (KNOTSLOTS-1)

!*       1.2   Time slot mid times

DO JTSL = 1 , KNOTSLOTS
  ZMIDT(JTSL) = (JTSL-1) * ZTSLOT
ENDDO

!*       1.3   Time slot vs Time step
 
DO JTSL = 1 , KNOTSLOTS
  DO JTST = 0 , KSTOP
    ZTSTTS(JTSL,JTST)  = ZMIDT(JTSL) - REAL(NINT(JTST*PSTEP),JPRB)
  ENDDO
ENDDO

DO JTSL = 1 , KNOTSLOTS
  ZMIN         = ABS(ZTSTTS(JTSL,0))
  KTSLVSTST(JTSL) = 0
  DO JTST = 1 , KSTOP
    IF(ABS(ZTSTTS(JTSL,JTST)).LT.ZMIN) THEN
      ZMIN   = ABS(ZTSTTS(JTSL,JTST))
      KTSLVSTST(JTSL) = JTST
    ENDIF
  ENDDO
ENDDO

!     ------------------------------------------------------------------


RETURN
END SUBROUTINE TSLVSTST
