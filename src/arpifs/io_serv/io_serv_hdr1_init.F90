SUBROUTINE IO_SERV_HDR1_INIT (YDIOS, YDHDRS, YDHDRA, PTIME, LDSDAT)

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
!      P.Marguinaud : 10-10-2014 : Add optional arguments PTIME & LDSDAT
! ------------------------------------------------------------------------------

USE PARKIND1,   ONLY : JPRB
USE YOMHOOK,    ONLY : LHOOK, DR_HOOK
USE YOMIO_SERV, ONLY : IO_SERV
USE YOMIO_SERV_HDR, ONLY : IO_SERV_HDR1
USE YOMCT3,     ONLY : NSTEP
USE YOMRIP,     ONLY : YRRIP
USE YOMMP0,     ONLY : MYPROC
! ------------------------------------------------------------------------------

IMPLICIT NONE

TYPE (IO_SERV),       INTENT (IN)    :: YDIOS
TYPE (IO_SERV_HDR1),  INTENT (INOUT),  OPTIONAL :: YDHDRS
TYPE (IO_SERV_HDR1),  INTENT (INOUT),  OPTIONAL :: YDHDRA (:)
REAL (KIND=JPRB),     INTENT (IN),     OPTIONAL :: PTIME       ! Time increment relative to model time
LOGICAL,              INTENT (IN),     OPTIONAL :: LDSDAT

! ------------------------------------------------------------------------------

#include "abor1.intfb.h"

! ------------------------------------------------------------------------------

TYPE (IO_SERV_HDR1) :: YLHDRS
LOGICAL             :: LLSDAT
REAL (KIND=JPRB)    :: ZTIME

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK ('IO_SERV_HDR1_INIT',0,ZHOOK_HANDLE)

! ------------------------------------------------------------------------------

ZTIME = 0._JPRB
IF (PRESENT (PTIME)) ZTIME = PTIME

LLSDAT = .TRUE.
IF (PRESENT (LDSDAT)) LLSDAT = LDSDAT

IF (LLSDAT) THEN
  
! Copy current filename + date
  
  YLHDRS%ISTEP  = NSTEP
  
  YLHDRS%IDATEF = YDIOS%IDATEF
  
  ZTIME = REAL (NSTEP, JPRB) * YRRIP%TSTEP + ZTIME
  
  SELECT CASE (YDIOS%MODELPAR%NTIMEFMT)
    CASE (0)
      YLHDRS%IHH    = NINT(ZTIME/3600._JPRB)
      YLHDRS%IMM    = 0
      YLHDRS%ISS    = 0
    CASE (1)
      YLHDRS%IHH    = INT(ZTIME/3600._JPRB)
      YLHDRS%IMM    = NINT((ZTIME-YLHDRS%IHH*3600._JPRB)/60._JPRB)
      YLHDRS%ISS    = 0
    CASE (2)
      YLHDRS%IHH    = INT(ZTIME/3600._JPRB)
      YLHDRS%IMM    = INT((ZTIME-YLHDRS%IHH*3600._JPRB)/60._JPRB)
      YLHDRS%ISS    = NINT(ZTIME-YLHDRS%IHH*3600._JPRB-YLHDRS%IMM*60._JPRB)
    CASE DEFAULT
      CALL ABOR1 ('IO_SERV_HDR1_INIT: UNEXPECTED NTIMEFMT')
  END SELECT

ENDIF

YLHDRS%MYPROC = MYPROC


IF (PRESENT (YDHDRS)) YDHDRS = YLHDRS
IF (PRESENT (YDHDRA)) YDHDRA = YLHDRS

! ------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK ('IO_SERV_HDR1_INIT',1,ZHOOK_HANDLE)

END SUBROUTINE IO_SERV_HDR1_INIT
