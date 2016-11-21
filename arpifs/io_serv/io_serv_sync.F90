SUBROUTINE IO_SERV_SYNC (YDIOS, KTYPE, CDNAME)

!**** *IO_SERV_SYNC*  - Send a sync signal to the IO server

!**   Interface.
!     ----------
!        *CALL* *IO_SERV_SYNC (YDIOS, KTYPE)

!        Explicit arguments :
!        --------------------
!        YDIOS : io_serv struct
!        KTYPE : signal type

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO-FRANCE*
!      Original : 06-06-2013

!     Modifications.
!     --------------
!      P. Marguinaud : 10-10-2014 : Do not access model structures anymore 
!                                   (this caused the IO server to fail)
!      F. Vana         17-Dec-2015: Support for single precision

USE PARKIND1,        ONLY : JPIM, JPRB, JPRD
USE YOMHOOK,         ONLY : LHOOK, DR_HOOK
USE YOMIO_SERV,      ONLY : IO_SERV,               &
                          & NIO_SERV_PROCESS_RECV
USE YOMIO_SERV_HDR,  ONLY : IO_SERV_HDRF,          &
                          & NIO_SERV_HDRF_SIZE,    &
                          & IO_SERV_FREEZE_HDRF,   &
                          & NIO_SERV_HDR_TYPE_STO
USE MPL_MPIF,        ONLY : MPI_REAL8, MPI_REAL4
USE MPL_SEND_MOD,    ONLY : MPL_SEND

IMPLICIT NONE

TYPE (IO_SERV),      INTENT (INOUT) :: YDIOS
INTEGER (KIND=JPIM), INTENT (IN)    :: KTYPE
CHARACTER (LEN=*),   INTENT (IN)    :: CDNAME

#include "io_serv_log.intfb.h"
#include "io_serv_hdr1_init.intfb.h"

TYPE (IO_SERV_HDRF)  :: YLHF
REAL (KIND=JPRB)     :: ZM (NIO_SERV_HDRF_SIZE)
INTEGER (KIND=JPIM)  :: IPROC
INTEGER (KIND=JPIM)  :: ITAG
INTEGER (KIND=JPIM)  :: IERR
LOGICAL              :: LLSTOP

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK ('IO_SERV_SYNC',0,ZHOOK_HANDLE)

YDIOS%NIO_SERV_TAG=YDIOS%NIO_SERV_TAG+1
ITAG=YDIOS%NIO_SERV_TAG

LLSTOP = KTYPE == NIO_SERV_HDR_TYPE_STO

CALL IO_SERV_HDR1_INIT (YDIOS, YLHF%YH1, LDSDAT=.NOT. LLSTOP)

YLHF%YH1%NTYPE  = KTYPE

ZM = IO_SERV_FREEZE_HDRF (YLHF)

YDIOS%ISEND = YDIOS%ISEND + 1
YDIOS%ISENDSIZE = YDIOS%ISENDSIZE + SIZE (ZM)

IF (YDIOS%NPROCESS_LEVEL >= NIO_SERV_PROCESS_RECV) THEN

  DO IPROC = 1, YDIOS%NPROC_IO 
    IF (LLSTOP) THEN
! MPL has been shutdown, hence no buffer space is available; 
! send in synchronous mode with direct MPI
      IF (JPRB == JPRD) THEN
        ! Double precision
        CALL MPI_SSEND (ZM, NIO_SERV_HDRF_SIZE, MPI_REAL8, &
                    & YDIOS%MYPROCS_IO(IPROC)-1, ITAG,     &
                    & YDIOS%NCOMM_WRIO, IERR)
      ELSE
        ! Single precision
        CALL MPI_SSEND (ZM, NIO_SERV_HDRF_SIZE, MPI_REAL4, &
                    & YDIOS%MYPROCS_IO(IPROC)-1, ITAG,     &
                    & YDIOS%NCOMM_WRIO, IERR)
      ENDIF
    ELSE
      CALL MPL_SEND (ZM, KCOMM=YDIOS%NCOMM_WRIO,        &
                   & KDEST=YDIOS%MYPROCS_IO(IPROC),     &
                   & KTAG=ITAG, CDSTRING='IO_SERV_SYNC')
    ENDIF

ENDDO

ENDIF

IF (YDIOS%LDBUG) THEN
  CALL IO_SERV_LOG (YDIOS, CDNAME, 3_JPIM)
ENDIF

IF (LHOOK) CALL DR_HOOK ('IO_SERV_SYNC',1,ZHOOK_HANDLE)

END SUBROUTINE IO_SERV_SYNC

