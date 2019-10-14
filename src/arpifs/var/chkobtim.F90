SUBROUTINE CHKOBTIM(YDGEOMETRY,YDRIP,LDSLOT,KACTIM,YDODB)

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
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIMO  , ONLY : NOBTOTG
USE YOMCT0   , ONLY : LOBS
USE YOMCT3   , ONLY : NSTEP
USE YOMRIP   , ONLY : TRIP
USE YOMECTAB , ONLY : YECVAR, NTSLVSTST, MTSLOTNO
USE YOMVAR   , ONLY : NITER4D
USE YOMLUN   , ONLY : NULOUT
USE DBASE_MOD, ONLY : DBASE
!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
TYPE(TRIP)        ,INTENT(INOUT) :: YDRIP
LOGICAL           ,INTENT(INOUT) :: LDSLOT 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KACTIM 
CLASS(DBASE),INTENT(INOUT) :: YDODB

!     ------------------------------------------------------------------

LOGICAL :: LLFIRST

REAL(KIND=JPRB) :: ZSTATI
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "obsprep.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CHKOBTIM',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(TSTEP=>YDRIP%TSTEP)
!     ------------------------------------------------------------------

!*       1.    Check if timeslot(s) to be used with this timestep
!              --------------------------------------------------

IF(LOBS)THEN
  ZSTATI = REAL(NINT(NSTEP*TSTEP),JPRB)
  LLFIRST  = .TRUE.

  DO WHILE(NTSLVSTST(KACTIM) == NSTEP ) 
    MTSLOTNO  = KACTIM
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
       & MTSLOTNO,NSTEP,ZSTATI  
    ENDIF
    CALL OBSPREP(YDGEOMETRY,MTSLOTNO,YDODB)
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
