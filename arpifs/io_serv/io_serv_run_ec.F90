SUBROUTINE IO_SERV_RUN_EC (YDIOS)

!**** *IO_SERV_RUN_EC*  - Runs IO server

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO-FRANCE*
!      Original : 10-06-2013

!     Modifications.
!     --------------
!      P. Marguinaud : 10-10-2014 : Use IO_SERV_RECV_REQ


USE PARKIND1,       ONLY : JPRB, JPIM
USE YOMHOOK,        ONLY : DR_HOOK, LHOOK
USE YOMIO_SERV,     ONLY : IO_SERV,               &
                         & NIO_SERV_PROCESS_RECV
USE YOMIO_SERV_HDR,      ONLY : &
                              & NIO_SERV_HDR_TYPE_WFL, &
                              & NIO_SERV_HDR_TYPE_STO, &
                              & NIO_SERV_HDR_TYPE_CLO
USE YOMIO_SERV_REQ,      ONLY : IO_SERV_REQ
USE FDBSUBS_MOD, ONLY : ICLOSEFDBSUBS

IMPLICIT NONE

TYPE(IO_SERV), INTENT (INOUT) :: YDIOS

#include "io_serv_recv_req.intfb.h"
#include "io_serv_write_ec.intfb.h"
#include "io_serv_close_ec.intfb.h"
#include "io_serv_free_req.intfb.h"
#include "abor1.intfb.h"

TYPE (IO_SERV_REQ),   POINTER :: YLREQ

INTEGER (KIND=JPIM) :: IRET

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('IO_SERV_RUN_EC',0,ZHOOK_HANDLE)

! Receive loop

IF (YDIOS%NPROCESS_LEVEL >= NIO_SERV_PROCESS_RECV) THEN

  DO 

    CALL IO_SERV_RECV_REQ (YDIOS, YLREQ)

    SELECT CASE (YLREQ%YHDR%YH1%NTYPE)

      CASE (NIO_SERV_HDR_TYPE_WFL)

        CALL IO_SERV_WRITE_EC (YDIOS, YLREQ%YHDR, YLREQ%IFLOFF, YLREQ%ZFLBU1, YLREQ%YFLDSC)

      CASE (NIO_SERV_HDR_TYPE_CLO)

        CALL IO_SERV_CLOSE_EC (YDIOS, YLREQ)

      CASE (NIO_SERV_HDR_TYPE_STO)

        CALL IO_SERV_FREE_REQ (YLREQ)
        EXIT

      CASE DEFAULT

        CALL ABOR1 ('IO_SERV_RUN_EC: UNEXPECTED REQUEST TYPE')

    END SELECT

    CALL IO_SERV_FREE_REQ (YLREQ)

  ENDDO

ENDIF

IF (YDIOS%MODELPAR%YECGRIB%LFDBOP) THEN
  IRET = ICLOSEFDBSUBS(YDIOS%MODELPAR%YECGRIB%NFDBREF)
ENDIF

IF (LHOOK) CALL DR_HOOK('IO_SERV_RUN_EC',1,ZHOOK_HANDLE)

END SUBROUTINE IO_SERV_RUN_EC

