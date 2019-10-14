SUBROUTINE IO_SERV_HDR1_INIT(YDIOS,YDHDRS,YDHDRA,PTSTEP,PTIME,LDSDAT,PTDEC)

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

USE PARKIND1      , ONLY : JPRB, JPIM
USE YOMHOOK       , ONLY : LHOOK, DR_HOOK
USE YOMIO_SERV    , ONLY : IO_SERV
USE YOMIO_SERV_HDR, ONLY : IO_SERV_HDR1
USE YOMCT3        , ONLY : NSTEP
USE YOMMP0        , ONLY : MYPROC
USE YOMCT0        , ONLY : LARPEGEF
! ------------------------------------------------------------------------------

IMPLICIT NONE

TYPE (IO_SERV)     , INTENT (IN)    :: YDIOS
TYPE (IO_SERV_HDR1), INTENT (INOUT),  OPTIONAL :: YDHDRS
TYPE (IO_SERV_HDR1), INTENT (INOUT),  OPTIONAL :: YDHDRA (:)
REAL (KIND=JPRB)   , INTENT (IN)   ,  OPTIONAl :: PTSTEP      ! timestep
REAL (KIND=JPRB)   , INTENT (IN)   ,  OPTIONAL :: PTIME       ! Time increment relative to model time
LOGICAL            , INTENT (IN)   ,  OPTIONAL :: LDSDAT
REAL (KIND=JPRB)   , INTENT (IN)   ,  OPTIONAL :: PTDEC       ! Time increment relative to model time

! ------------------------------------------------------------------------------

#include "abor1.intfb.h"
#include "faddate.h"

! ------------------------------------------------------------------------------

TYPE (IO_SERV_HDR1) :: YLHDRS
LOGICAL             :: LLSDAT
REAL (KIND=JPRB)    :: ZTIME
REAL (KIND=JPRB)    :: ZTDEC
REAL (KIND=JPRB)    :: ZTSTEP

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK ('IO_SERV_HDR1_INIT',0,ZHOOK_HANDLE)

! ------------------------------------------------------------------------------

ZTIME = 0._JPRB
IF (PRESENT (PTIME)) ZTIME = PTIME

ZTSTEP = 0._JPRB
IF (PRESENT (PTSTEP)) ZTSTEP = PTSTEP

LLSDAT = .TRUE.
IF (PRESENT (LDSDAT)) LLSDAT = LDSDAT

ZTDEC = 0._JPRB
IF (PRESENT (PTDEC)) ZTDEC = PTDEC

IF (LLSDAT) THEN
  
! Copy current filename + date
  
  YLHDRS%ISTEP  = NSTEP
  
  YLHDRS%IDATEF = YDIOS%IDATEF
  
  IF (.NOT. PRESENT(PTSTEP)) CALL ABOR1('Trying to call IO_SERV_HDR1_INIT with the date but no timestep: inconsistent')
  ZTIME = REAL (NSTEP, JPRB) * ZTSTEP + ZTIME - ZTDEC

  IF (ZTDEC /= 0._JPRB) THEN
    CALL FADDATE (YLHDRS%IDATEF, ZTDEC)
  ENDIF
  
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
