SUBROUTINE IO_SERV_RECLAIM_BUF_SPACE (YDIOS, LDWAIT, KPENDING)

!**** *IO_SERV_RECLAIM_BUF_SPACE*  - Wait for a MPI request to complete

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO FRANCE* 
!      Original : 01-01-2011

! The IO_SERV_BUF array is reordered; pending requests are at the
! beginning, then come requests which have completed, and eventually
! free slots

! IARRAY_OF_REQUESTS    array of pending requests (input of mpl_testsome)
! IARRAY_OF_INDICES     array of indices of completed requests (output of mpl_testsome);
!                       only entries (1..IOUTCOUNT) are valid
! IARRAY_OF_INDICES1    array of indices of still pending requests (output of mpl_testsome)
!                       only entries (1..IOUTCOUNT1) are valid


USE PARKIND1,          ONLY : JPIM, JPRB
USE YOMHOOK,           ONLY : LHOOK, DR_HOOK
USE YOMIO_SERV,        ONLY : IO_SERV,              &
                            & IO_SERV_MEM_BLOCK,    &
                            & NIO_SERV_PROCESS_RECV
USE MPL_TESTSOME_MOD,  ONLY : MPL_TESTSOME
IMPLICIT NONE

TYPE(IO_SERV),      INTENT (INOUT) :: YDIOS
! LDWAIT==.TRUE. forces MPI to wait until a request has completed
LOGICAL,            INTENT (IN)    :: LDWAIT
! Number of pending requests (on output)
INTEGER(KIND=JPIM), INTENT (OUT)   :: KPENDING

#include "io_serv_log.intfb.h"

INTEGER(KIND=JPIM)      :: IARRAY_OF_REQUESTS (YDIOS%NIO_SERV_BUF_CURSIZE)
INTEGER(KIND=JPIM)      :: IARRAY_OF_INDICES  (YDIOS%NIO_SERV_BUF_CURSIZE)
INTEGER(KIND=JPIM)      :: IARRAY_OF_INDICES1 (YDIOS%NIO_SERV_BUF_CURSIZE)
INTEGER(KIND=JPIM)      :: IOUTCOUNT
INTEGER(KIND=JPIM)      :: IOUTCOUNT1
INTEGER(KIND=JPIM)      :: IREQ
TYPE(IO_SERV_MEM_BLOCK) :: YLISMB (YDIOS%NIO_SERV_BUF_CURSIZE)
LOGICAL                 :: LLSEND
CHARACTER(LEN=128)      :: CLMESS


REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK ('IO_SERV_RECLAIM_BUF_SPACE',0,ZHOOK_HANDLE)

LLSEND = YDIOS%NPROCESS_LEVEL >= NIO_SERV_PROCESS_RECV

IF (YDIOS%LDBUG) THEN
  WRITE (CLMESS, '("reclaim cur=""",I3.3,""" max=""",I3.3,"""")') &
               & YDIOS%NIO_SERV_BUF_CURSIZE, & 
               & YDIOS%NIO_SERV_BUF_MAXSIZE
  CALL IO_SERV_LOG (YDIOS, CLMESS, 1_JPIM)
ENDIF

IF (YDIOS%NIO_SERV_BUF_CURSIZE == 0) THEN
  KPENDING = 0
  IF (YDIOS%LDBUG) THEN
    CALL IO_SERV_LOG (YDIOS, "reclaim", 2_JPIM)
  ENDIF
  IF (LHOOK) CALL DR_HOOK ('IO_SERV_RECLAIM_BUF_SPACE',1,ZHOOK_HANDLE)
  RETURN
ENDIF

IARRAY_OF_REQUESTS = YDIOS%IO_SERV_BUF(1:YDIOS%NIO_SERV_BUF_CURSIZE)%NREQID

IF (LDWAIT .AND. YDIOS%LWARN) THEN
  CALL IO_SERV_LOG (YDIOS, "wait")
ENDIF

IF (LLSEND) THEN

  CALL MPL_TESTSOME (KARRAY_OF_REQUESTS=IARRAY_OF_REQUESTS,       &
                   & KARRAY_OF_INDICES=IARRAY_OF_INDICES,         &
                   & KARRAY_OF_INDICES1=IARRAY_OF_INDICES1,       &
                   & KOUTCOUNT=IOUTCOUNT, KOUTCOUNT1=IOUTCOUNT1,  &
                   & LDWAIT=LDWAIT, CDSTRING='IO_SERV_RECLAIM_BUF_SPACE')

ELSE

  IF (LDWAIT) THEN
    IARRAY_OF_INDICES   = (/ (IREQ, IREQ = 1, YDIOS%NIO_SERV_BUF_CURSIZE) /)
    IOUTCOUNT           = YDIOS%NIO_SERV_BUF_CURSIZE
    IARRAY_OF_INDICES1  = -1
    IOUTCOUNT1          = 0
  ELSE
    IARRAY_OF_INDICES   = -1
    IOUTCOUNT           = 0
    IARRAY_OF_INDICES1  = (/ (IREQ, IREQ = 1, YDIOS%NIO_SERV_BUF_CURSIZE) /)
    IOUTCOUNT1          = YDIOS%NIO_SERV_BUF_CURSIZE
  ENDIF

ENDIF

IF (YDIOS%LDBUG) THEN
  WRITE (CLMESS, '("reclaimed count=""",I3.3,""" pending=""",I3.3,"""")') &
                  & IOUTCOUNT, IOUTCOUNT1
  CALL IO_SERV_LOG (YDIOS, CLMESS)
ENDIF

IF (IOUTCOUNT > 0) THEN

! repack buffer list : pending requests at the beginning, satisfied requests
! at the end of the list
  YLISMB = YDIOS%IO_SERV_BUF (1:YDIOS%NIO_SERV_BUF_CURSIZE) ! temp copy
  YDIOS%IO_SERV_BUF (1:IOUTCOUNT1)                      = YLISMB (IARRAY_OF_INDICES1 (1:IOUTCOUNT1))
  YDIOS%IO_SERV_BUF (IOUTCOUNT1+1:IOUTCOUNT1+IOUTCOUNT) = YLISMB (IARRAY_OF_INDICES  (1:IOUTCOUNT))

ENDIF

KPENDING = IOUTCOUNT1

IF (YDIOS%LDBUG) THEN
  CALL IO_SERV_LOG (YDIOS, 'reclaim', 2_JPIM)
ENDIF

IF (LHOOK) CALL DR_HOOK ('IO_SERV_RECLAIM_BUF_SPACE',1,ZHOOK_HANDLE)

END SUBROUTINE IO_SERV_RECLAIM_BUF_SPACE

