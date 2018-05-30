SUBROUTINE IO_SERV_SEND_SORT (YDIOS, PBUF)

!**** *IO_SERV_SEND_SORT*  - Read fields from coupling files and distribute them
!                            to the model

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO FRANCE* 
!      Original : 01-10-2014


USE PARKIND1, ONLY : JPRB, JPIM
USE YOMHOOK, ONLY : LHOOK, DR_HOOK

USE YOMIO_SERV,     ONLY : IO_SERV
USE YOMIO_SERV_HDR, ONLY : IO_SERV_HDRG,           &
                         & IO_SERV_THAW_HDRG,      &
                         & NIO_SERV_HDRG_SIZE

USE IOFLDDESC_MOD, ONLY : &
                        & NIOFLDDESC_SIZE,         &
                        & IOFLDDESC_THAW

USE YOMIO_SERV_REQ,   ONLY : IO_SERV_REQ

IMPLICIT NONE

TYPE (IO_SERV),       INTENT (INOUT) :: YDIOS
REAL (KIND=JPRB),     INTENT (IN)    :: PBUF (:)

#include "abor1.intfb.h"
#include "io_serv_get_req.intfb.h"
#include "io_serv_req_done.intfb.h"

INTEGER (KIND=JPIM)              :: IOFF           ! Offset in PBUF
INTEGER (KIND=JPIM)              :: IFLD, JFLD     ! Field index, number of fields
TYPE (IO_SERV_HDRG)              :: YLHG
TYPE (IO_SERV_REQ),  POINTER     :: YLREQ


REAL (KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK ('IO_SERV_SEND_SORT',0,ZHOOK_HANDLE)

IOFF = 0

! Read header & check consistency
YLHG = IO_SERV_THAW_HDRG (PBUF (IOFF+1:IOFF+NIO_SERV_HDRG_SIZE))

CALL IO_SERV_GET_REQ (YDIOS, YLREQ, YLHG)

! Init offset

IOFF = IOFF + NIO_SERV_HDRG_SIZE + YLHG%IPAD

! Decode field data

IF (YLHG%YH2%IHASFLDSC == 0) CALL ABOR1 ('IO_SERV_SEND_SORT: FIELD DESCRIPTORS WERE EXPECTED')

JFLD = YLHG%YH2%NFLDS

! Unpack field descriptors
DO IFLD = 1, JFLD
  YLREQ%YFLDSC (IFLD) = IOFLDDESC_THAW (PBUF (IOFF+1:IOFF+NIOFLDDESC_SIZE))
  IOFF = IOFF + NIOFLDDESC_SIZE
ENDDO

IF (IOFF /= SIZE (PBUF)) &
  & CALL ABOR1 ('IO_SERV_SEND_SORT: WRONG MESSAGE LENGTH')

YLREQ%LLDONE = .TRUE.
CALL IO_SERV_REQ_DONE (YDIOS, YLREQ)

IF (LHOOK) CALL DR_HOOK ('IO_SERV_SEND_SORT',1,ZHOOK_HANDLE)

END SUBROUTINE IO_SERV_SEND_SORT

