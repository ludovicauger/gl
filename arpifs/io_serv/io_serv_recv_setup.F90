SUBROUTINE IO_SERV_RECV_SETUP (YDIOS)

!**** *IO_SERV_RECV_SETUP*  - Specific setup to io_serv tasks

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO-FRANCE*
!      Original : 01-01-2011

!     Modifications :
!     P. Marguinaud : 10-10-2013 : Remove pthreads & fifo stuff
!     P. Marguinaud : 10-10-2014 : Change to output directory


USE PARKIND1,   ONLY : JPIM, JPRB
USE YOMHOOK,    ONLY : LHOOK, DR_HOOK
USE YOMIO_SERV, ONLY : IO_SERV

IMPLICIT NONE

TYPE (IO_SERV), INTENT (INOUT) :: YDIOS

CHARACTER(LEN=32)   :: CLDIR

REAL (KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK ('IO_SERV_RECV_SETUP',0,ZHOOK_HANDLE)

CALL FI_CHDIR (TRIM (YDIOS%COFDIR))

! Create a private directory and change to it

WRITE (CLDIR, '("io_serv.",I6.6,".d")') YDIOS%MYPROC_IO
CALL FI_MKDIR (TRIM(CLDIR))
CALL FI_CHDIR (TRIM(CLDIR))

IF (LHOOK) CALL DR_HOOK ('IO_SERV_RECV_SETUP',1,ZHOOK_HANDLE)

END SUBROUTINE IO_SERV_RECV_SETUP
