SUBROUTINE IO_SERV_RUN_MF (YDIOS)

!**** *IO_SERV_RUN_MF*  - Runs IO server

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
USE YOMIO_SERV_FALFI,    ONLY : IO_SERV_FALFI
USE YOMIO_SERV_HDR,      ONLY : &
                              & NIO_SERV_HDR_TYPE_WFL, &
                              & NIO_SERV_HDR_TYPE_RFL, &
                              & NIO_SERV_HDR_TYPE_STO, &
                              & NIO_SERV_HDR_TYPE_CLO
USE YOMIO_SERV_REQ,      ONLY : IO_SERV_REQ

IMPLICIT NONE

TYPE(IO_SERV), INTENT (INOUT) :: YDIOS

#include "io_serv_recv_req.intfb.h"
#include "io_serv_write.intfb.h"
#include "io_serv_close.intfb.h"
#include "io_serv_setup_fa.intfb.h"
#include "io_serv_cleanup_fa.intfb.h"
#include "io_serv_free_req.intfb.h"
#include "io_serv_read_send.intfb.h"
#include "abor1.intfb.h"

TYPE (IO_SERV_FALFI)          :: YLFLW
TYPE (IO_SERV_FALFI), POINTER :: YLFLC (:)
TYPE (IO_SERV_REQ),   POINTER :: YLREQ

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('IO_SERV_RUN_MF',0,ZHOOK_HANDLE)

! Setup FA

CALL IO_SERV_SETUP_FA (YDIOS, YLFLC, YLFLW)

! Receive loop

IF (YDIOS%NPROCESS_LEVEL >= NIO_SERV_PROCESS_RECV) THEN

  DO 

    CALL IO_SERV_RECV_REQ (YDIOS, YLREQ)

    SELECT CASE (YLREQ%YHDR%YH1%NTYPE)

      CASE (NIO_SERV_HDR_TYPE_WFL)

        CALL IO_SERV_WRITE (YDIOS, YLREQ, YLFLC, YLFLW)

      CASE (NIO_SERV_HDR_TYPE_RFL)

        CALL IO_SERV_READ_SEND (YDIOS, YLREQ, YLFLC)

      CASE (NIO_SERV_HDR_TYPE_CLO)

        CALL IO_SERV_CLOSE (YDIOS, YLREQ)

      CASE (NIO_SERV_HDR_TYPE_STO)

        CALL IO_SERV_FREE_REQ (YLREQ)
        EXIT

      CASE DEFAULT

        CALL ABOR1 ('IO_SERV_RUN_MF: UNEXPECTED REQUEST TYPE')

    END SELECT

    CALL IO_SERV_FREE_REQ (YLREQ)

  ENDDO

ENDIF

! Cleanup

CALL IO_SERV_CLEANUP_FA (YDIOS, YLFLC, YLFLW)

IF (LHOOK) CALL DR_HOOK('IO_SERV_RUN_MF',1,ZHOOK_HANDLE)

END SUBROUTINE IO_SERV_RUN_MF

