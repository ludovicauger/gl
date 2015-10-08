SUBROUTINE CHKOBTIM(YDGEOMETRY,LDSLOT,KACTIM)

!**** *CHKOBTIM* - Controls if an observation time slot is available.
!                  (3D/4D VAR)

!     Purpose.
!     --------
!     Controls time slot.

!**   Interface.
!     ----------
!        *CALL* *CNT4AD

!        Explicit arguments :
!        --------------------
!        LDSLOT : .T. IF A TIME SLOT IS TO BE USED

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
!      Jean-Noel Thepaut *ECMWF*
!      Original : 92-07-20

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      G. Desroziers 04-06-18 LDSLOT actually INTENT(INOUT)
!      K. Yessad (July 2014): Move some variables.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIMO  , ONLY : NOBTOTG
USE YOMCT0   , ONLY : LOBS
USE YOMCT3   , ONLY : NSTEP
USE YOMRIP   , ONLY : YRRIP
USE YOMECTAB , ONLY : YECVAR, NTSLVSTST
USE YOMVAR   , ONLY : NITER4D
USE YOMLUN   , ONLY : NULOUT

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)       :: YDGEOMETRY
LOGICAL           ,INTENT(INOUT) :: LDSLOT 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KACTIM 

!     ------------------------------------------------------------------

LOGICAL :: LLFIRST

REAL(KIND=JPRB) :: ZSTATI
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "obsprep.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CHKOBTIM',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(TSTEP=>YRRIP%TSTEP)
!     ------------------------------------------------------------------

!*       1.    Check if timeslot(s) to be used with this timestep
!              --------------------------------------------------

IF(LOBS)THEN
  ZSTATI = REAL(NINT(NSTEP*TSTEP),JPRB)
  LLFIRST  = .TRUE.

  DO WHILE(NTSLVSTST(KACTIM) == NSTEP ) 
    YECVAR%NTSLOTNO  = KACTIM
    IF(LLFIRST) THEN
      LLFIRST  = .FALSE.
      YECVAR%NTSLOTNOS = KACTIM
    ENDIF
    YECVAR%NTSLOTNOE = KACTIM
    KACTIM    = KACTIM + 1
    IF (NITER4D == 0 ) THEN
      WRITE(UNIT=NULOUT,FMT='('' CHKOBTIM;'','' TIME SLOT NO. : '',I3&
       & ,'' TO BE USED WITH TIME STEP (NSTEP) : '',I3&
       & ,'' ; MODEL TIME (SINCE START) : '',F6.0)')&
       & YECVAR%NTSLOTNO,NSTEP,ZSTATI  
    ENDIF
    CALL OBSPREP(YDGEOMETRY,YECVAR%NTSLOTNO)
    IF(NOBTOTG > 0) THEN
      LDSLOT=.TRUE.
    ENDIF
  ENDDO
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CHKOBTIM',1,ZHOOK_HANDLE)
END SUBROUTINE CHKOBTIM
