SUBROUTINE IO_SERV_SEND (YDIOS, PBUF, KPRIOS)

!**** *IO_SERV_SEND*  - Send data to the IO server (model side)

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO FRANCE* 
!      Original : 01-01-2011

!      Modifications :
!      P.Marguinaud : 11-0Ã9-2012 : Fix bug


USE PARKIND1,     ONLY : JPIM, JPRB
USE YOMHOOK,      ONLY : LHOOK, DR_HOOK
USE YOMIO_SERV,   ONLY : IO_SERV,                        &
                       & NIO_SERV_SEND_BLOCKING_STD,     &
                       & NIO_SERV_SEND_NON_BLOCKING_STD, &
                       & NIO_SERV_PROCESS_RECV,          &
                       & IO_SERV_MEM_BLOCK
USE MPL_SEND_MOD, ONLY : MPL_SEND

USE MPL_DATA_MODULE, ONLY : &
                     & JP_BLOCKING_STANDARD, &
                     & JP_NON_BLOCKING_STANDARD


IMPLICIT NONE

! IO server
TYPE(IO_SERV),      INTENT (INOUT)        :: YDIOS
! Buffer to be sent
REAL(KIND=JPRB),    POINTER               :: PBUF(:,:)
! IO server task rank
INTEGER(KIND=JPIM), INTENT (IN), OPTIONAL :: KPRIOS

#include "abor1.intfb.h"
#include "io_serv_log.intfb.h"

TYPE(IO_SERV_MEM_BLOCK), POINTER :: YLIOBL
INTEGER(KIND=JPIM)               :: ITAG
INTEGER(KIND=JPIM)               :: IPROC
INTEGER(KIND=JPIM)               :: IDEST
INTEGER(KIND=JPIM)               :: I
CHARACTER(LEN=32)                :: CLADDR
CHARACTER(LEN=128)               :: CLMESS
LOGICAL                          :: LLSEND
REAL(KIND=JPRB) :: ZHOOK_HANDLE


IF (LHOOK) CALL DR_HOOK ('IO_SERV_SEND',0,ZHOOK_HANDLE)

LLSEND = YDIOS%NPROCESS_LEVEL >= NIO_SERV_PROCESS_RECV

YDIOS%NIO_SERV_TAG=YDIOS%NIO_SERV_TAG+1
ITAG=YDIOS%NIO_SERV_TAG

IF (PRESENT (KPRIOS)) THEN

  IPROC=KPRIOS

ELSE

! Round-robin selection
  IPROC=1+MODULO(ITAG,YDIOS%NPROC_IO)

ENDIF

IDEST=YDIOS%MYPROCS_IO(IPROC)

IF (YDIOS%LDBUG .AND. LLSEND) THEN

  CALL PADDRS (CLADDR, PBUF (1, 1))
  WRITE (CLMESS, '("send p=""'//TRIM(CLADDR)//'"" count=""",I10.10,&
            &""" tag=""",I6.6,""" dest=""",I6.6,"""")')            &
            & SIZE(PBUF), ITAG, IDEST
  CALL IO_SERV_LOG (YDIOS, CLMESS)

ENDIF


IF (YDIOS%NIO_SERV_METHOD == NIO_SERV_SEND_BLOCKING_STD) THEN

  IF (LLSEND) &
    & CALL MPL_SEND (PBUF, KCOMM=YDIOS%NCOMM_WRIO, KDEST=IDEST, &
    &                KTAG=ITAG, CDSTRING='IO_SERV_SEND',        &
    &                KMP_TYPE=JP_BLOCKING_STANDARD)

  IF (YDIOS%LDBUG) THEN

    CALL PADDRS (CLADDR, PBUF (1, 1))
    CALL IO_SERV_LOG (YDIOS, 'deallocate p="'//TRIM(CLADDR)//'"')

  ENDIF

  DEALLOCATE (PBUF)
  NULLIFY (PBUF)

ELSEIF (YDIOS%NIO_SERV_METHOD == NIO_SERV_SEND_NON_BLOCKING_STD) THEN


! Check buffer was allocated by the IO server
  YLIOBL => NULL ()
  DO I = 1, YDIOS%NIO_SERV_BUF_CURSIZE
    IF (ASSOCIATED (PBUF, YDIOS%IO_SERV_BUF (I)%R)) THEN
      YLIOBL => YDIOS%IO_SERV_BUF (I)
      EXIT
    ENDIF
  ENDDO

  IF (.NOT. ASSOCIATED (YLIOBL)) THEN
    CALL ABOR1 ('PBUF WAS NOT ALLOCATED WITH IO_SERV_ALLOC_BUF')
  ENDIF

  IF (LLSEND) THEN

    CALL MPL_SEND (PBUF, KCOMM=YDIOS%NCOMM_WRIO, KDEST=IDEST, &
                  & KTAG=ITAG, CDSTRING='IO_SERV_SEND',       &
                  & KMP_TYPE=JP_NON_BLOCKING_STANDARD,        &
                  & KREQUEST=YLIOBL%NREQID)

  ELSE
 
    YLIOBL%NREQID = 1

  ENDIF

ENDIF


IF (LHOOK) CALL DR_HOOK ('IO_SERV_SEND',1,ZHOOK_HANDLE)

END SUBROUTINE IO_SERV_SEND
