SUBROUTINE IO_SERV_RECV_SORT (YDIOS, PBUF)

!**** *IO_SERV_RECV_SORT*  - Receive model data and recreate whole fields

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO FRANCE*
!      Original : 09-11-2012

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK, ONLY : LHOOK, DR_HOOK

USE YOMIO_SERV, ONLY : IO_SERV
USE YOMIO_SERV_HDR, ONLY : IO_SERV_HDRG,           &
                         & IO_SERV_THAW_HDRG,      &
                         & NIO_SERV_HDR_IDOM_MDL,  &
                         & NIO_SERV_HDR_IDOM_MDP,  &
                         & NIO_SERV_HDR_IDOM_FPA,  &
                         & NIO_SERV_HDRG_SIZE

USE YOMIO_SERV_REQ, ONLY : IO_SERV_REQ

USE IOFLDDESC_MOD, ONLY : IOFLDDESC,               &
                        & OPERATOR (/=),           &
                        & NIOFLDDESC_SIZE,         &
                        & IOFLDDESC_THAW

IMPLICIT NONE

TYPE (IO_SERV),                INTENT (INOUT) :: YDIOS
REAL (KIND=JPRB),              INTENT (IN)    :: PBUF (:)

#include "io_serv_get_req.intfb.h"
#include "io_serv_recv_term.intfb.h"
#include "io_serv_req_done.intfb.h"
#include "abor1.intfb.h"

INTEGER (KIND=JPIM)          :: IOFF
TYPE (IOFLDDESC)             :: YLFLDSC        ! Field descriptor
INTEGER (KIND=JPIM)          :: IFLDS          ! Field descriptor size
INTEGER (KIND=JPIM)          :: JFLD           ! Field index
INTEGER (KIND=JPIM)          :: JDOM           ! Number of domain (model=1,fullpos>=1)
TYPE (IO_SERV_REQ),  POINTER :: YLREQ          ! Request
INTEGER (KIND=JPIM)          :: JPE            ! Processing element
INTEGER (KIND=JPIM)          :: JPL            ! Local index
INTEGER (KIND=JPIM)          :: JPG            ! Global index
INTEGER (KIND=JPIM), POINTER :: ISORTL2G (:,:) !  
TYPE (IO_SERV_HDRG)          :: YLHG

REAL (KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('IO_SERV_RECV_SORT',0,ZHOOK_HANDLE)


IOFF = 0

! Retrieve field descriptor size
IFLDS = NIOFLDDESC_SIZE

! Read header & check consistency
YLHG = IO_SERV_THAW_HDRG (PBUF (IOFF+1:IOFF+NIO_SERV_HDRG_SIZE))

! Select parameters
SELECT CASE (YLHG%YH1%IDOM)

  CASE (NIO_SERV_HDR_IDOM_FPA) 

    JPE        = YLHG%YH2%NPELOC
    ISORTL2G   => YDIOS%MODELPAR%IFPSORTL2G
    JDOM       = YDIOS%MODELPAR%NFPDOM

  CASE (NIO_SERV_HDR_IDOM_MDL,NIO_SERV_HDR_IDOM_MDP)

    IF (YLHG%YH2%ISSPEC > 0) THEN
      JPE        =  YLHG%YH2%NPELOC
      ISORTL2G   => YDIOS%MODELPAR%ISPSORTL2G
    ELSE
      JPE        = YLHG%YH2%NPELOC
      ISORTL2G   => YDIOS%MODELPAR%IGPSORTL2G
    ENDIF
    JDOM = 1

  CASE DEFAULT

    CALL ABOR1 ('IO_SERV_RECV_SORT: UNEXPECTED DOMAIN')

END SELECT

! Get or create request
CALL IO_SERV_GET_REQ (YDIOS, YLREQ, YLHG)

! Init offset

IOFF = IOFF + NIO_SERV_HDRG_SIZE + YLHG%IPAD

! Decode field data

DO JFLD = 1, YLHG%YH2%NFLDS


! Retrieve field descriptors if present in message
  IF (YLHG%YH2%IHASFLDSC > 0) THEN

! Skip if field descriptors were already read

    IF (YLREQ%LHDROK) THEN

      IF (YDIOS%LFLDDESC_UNIQ) &
     & CALL ABOR1 ('IO_SERV_RECV_SORT: UNEXPECTED MULTIPLE FIELD DESCRIPTORS')

      IF (YDIOS%LFLDDESC_CHECK) THEN

        YLFLDSC = IOFLDDESC_THAW (PBUF (IOFF+1:IOFF+IFLDS))

        IF (YLREQ%YFLDSC (JFLD) /= YLFLDSC) THEN
          WRITE (*, *) YLREQ%YFLDSC (JFLD)
          WRITE (*, *) YLFLDSC
          CALL ABOR1 ('IO_SERV_RECV_SORT: INCONSISTENT FIELD HEADERS')
        ENDIF

      ENDIF

    ELSE

! Unpack field descriptor
      YLREQ%YFLDSC (JFLD) = IOFLDDESC_THAW (PBUF (IOFF+1:IOFF+IFLDS))
     
    ENDIF

    IOFF = IOFF + IFLDS

  ENDIF

! Sort field values

  DO JPL = 1, YLHG%YH2%NSIZEL
    JPG = ISORTL2G (JPL, JPE)
    IF (YLREQ%LARRAY2D) THEN
      YLREQ%ZFLBU2 (JPG, JFLD) = PBUF (IOFF+JPL)
    ELSE
      YLREQ%ZFLBU1 (YLREQ%IFLOFF (JFLD)+JPG) = PBUF (IOFF+JPL)
    ENDIF
  ENDDO

  IOFF = IOFF + YLHG%YH2%NSIZEL

ENDDO

IF (IOFF /= SIZE (PBUF)) &
  & CALL ABOR1 ('IO_SERV_RECV_SORT: WRONG MESSAGE LENGTH')

! Update request
YLREQ%LHDROK = (YLREQ%LHDROK) .OR. (YLHG%YH2%IHASFLDSC > 0) ! Read descriptors
YLREQ%NSIZER = YLREQ%NSIZER + YLHG%YH2%NSIZEL               ! Receive values count
YLREQ%NSIZED = YLREQ%NSIZED + SIZE (PBUF)
YLREQ%LLDONE = YLREQ%NSIZER == YLREQ%YHDR%YH2%NSIZEG

IF (YLREQ%NSIZER > YLREQ%YHDR%YH2%NSIZEG) THEN
  CALL ABOR1 ('IO_SERV_RECV_SORT: DIMENSION MISMATCH')
ENDIF

IF (YLREQ%LLDONE) THEN

  CALL IO_SERV_REQ_DONE (YDIOS, YLREQ)

  CALL IO_SERV_RECV_TERM (YDIOS, YLREQ)

ENDIF


IF (LHOOK) CALL DR_HOOK('IO_SERV_RECV_SORT',1,ZHOOK_HANDLE)

END SUBROUTINE IO_SERV_RECV_SORT

