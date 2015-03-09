SUBROUTINE IO_SERV_HDR1_INIT (YDIOS, YDHDRS, YDHDRA)

!**** *IO_SERV_HDR1_INIT*  - Init io_serv message headers (called by the model)

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO-FRANCE*
!      Original : 01-01-2011

!      Modifications :
!      ---------------
!      P.Marguinaud : 11-09-2012 : Add the capability to initialize an array
!      P.Marguinaud : 10-10-2013 : Take NTIMEFMT into account
!      K. Yessad (July 2014): Move some variables.
! ------------------------------------------------------------------------------

USE PARKIND1,   ONLY : JPRB
USE YOMHOOK,    ONLY : LHOOK, DR_HOOK
USE YOMIO_SERV, ONLY : IO_SERV
USE YOMIO_SERV_HDR, ONLY : IO_SERV_HDR1
USE YOMCT3,     ONLY : NSTEP
USE YOMRIP,     ONLY : YRRIP

! ------------------------------------------------------------------------------

IMPLICIT NONE

TYPE(IO_SERV),       INTENT(IN)    :: YDIOS
TYPE(IO_SERV_HDR1),  INTENT(INOUT), OPTIONAL :: YDHDRS
TYPE(IO_SERV_HDR1),  INTENT(INOUT), OPTIONAL :: YDHDRA (:)

! ------------------------------------------------------------------------------

#include "abor1.intfb.h"

! ------------------------------------------------------------------------------

TYPE(IO_SERV_HDR1) :: YLHDRS

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK ('IO_SERV_HDR1_INIT',0,ZHOOK_HANDLE)
ASSOCIATE(TSTEP=>YRRIP%TSTEP)
! ------------------------------------------------------------------------------

! Copy current filename + date

YLHDRS%ISTEP  = NSTEP

YLHDRS%IDATEF = YDIOS%IDATEF


SELECT CASE (YDIOS%MODELPAR%NTIMEFMT)
  CASE (0)
    YLHDRS%IHH    = NINT(REAL(NSTEP,JPRB)*TSTEP/3600._JPRB)
    YLHDRS%IMM    = 0
    YLHDRS%ISS    = 0
  CASE (1)
    YLHDRS%IHH    = INT(REAL(NSTEP,JPRB)*TSTEP/3600._JPRB)
    YLHDRS%IMM    = NINT((REAL(NSTEP,JPRB)*TSTEP-YLHDRS%IHH*3600._JPRB)/60._JPRB)
    YLHDRS%ISS    = 0
  CASE (2)
    YLHDRS%IHH    = INT(REAL(NSTEP,JPRB)*TSTEP/3600._JPRB)
    YLHDRS%IMM    = INT((REAL(NSTEP,JPRB)*TSTEP-YLHDRS%IHH*3600._JPRB)/60._JPRB)
    YLHDRS%ISS    = NINT(REAL(NSTEP,JPRB)*TSTEP-YLHDRS%IHH*3600._JPRB-YLHDRS%IMM*60._JPRB)
  CASE DEFAULT
    CALL ABOR1 ('IO_SERV_HDR1_INIT: UNEXPECTED NTIMEFMT')
END SELECT


IF (PRESENT (YDHDRS)) YDHDRS = YLHDRS
IF (PRESENT (YDHDRA)) YDHDRA = YLHDRS

! ------------------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK ('IO_SERV_HDR1_INIT',1,ZHOOK_HANDLE)
END SUBROUTINE IO_SERV_HDR1_INIT
