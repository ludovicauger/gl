SUBROUTINE IO_SERV_RECV_MAP (YDIOS, PBUF)

!**** *IO_SERV_RECV_MAP*  - 

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO FRANCE*
!      Original : 09-11-2012

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK, ONLY : LHOOK, DR_HOOK

USE YOMIO_SERV, ONLY : IO_SERV_FFIELD_FIFO_PUSH,   &
                     & IO_SERV_FFIELD_FIFO_ELT,    &
                     & IO_SERV
USE YOMIO_SERV_HDR, ONLY : IO_SERV_HDRG,           &
                         & IO_SERV_HDRF,           &
                         & NIO_SERV_HDR_IDOM_MDL,  &
                         & NIO_SERV_HDR_IDOM_FPA,  &
                         & NIO_SERV_HDRG_SIZE,     &
                         & NIO_SERV_HDRF_SIZE,     &
                         & CIO_SERV_HDR_MAGIC

USE YOMIO_SERV_REQ, ONLY : IO_SERV_REQ

USE IOFLDDESC_MOD, ONLY : IOFLDDESC,               &
                        & OPERATOR (/=),           &
                        & IOFLDDESC_GROK_SIZE,     &
                        & CIOFLDDESC_MAGIC

IMPLICIT NONE

TYPE (IO_SERV),   INTENT (INOUT) :: YDIOS
REAL (KIND=JPRB), INTENT (IN)    :: PBUF (:)

#include "io_serv_get_req.intfb.h"
#include "io_serv_del_req.intfb.h"
#include "io_serv_recv_fullpos.intfb.h"
#include "abor1.intfb.h"

TYPE(IO_SERV_FFIELD_FIFO_ELT), POINTER :: YLF
INTEGER (KIND=JPIM)          :: IOFF
INTEGER (KIND=JPIM)          :: IOFF_GA        ! Current offset
INTEGER (KIND=JPIM)          :: IOFF_GD        ! Data offset
INTEGER (KIND=JPIM)          :: IOFF_GH        ! Header offset
TYPE (IO_SERV_HDRG)          :: YLHG           ! General header
TYPE (IO_SERV_HDRF)          :: YLHF           ! Field header
INTEGER (KIND=JPIM)          :: IFLDS          ! Field descriptor size
INTEGER (KIND=JPIM)          :: JFLD           ! Field index
TYPE (IO_SERV_REQ),  POINTER :: YLREQ          ! Request
INTEGER (KIND=JPIM)          :: JPE            ! Processing element
INTEGER (KIND=JPIM)          :: JPL            ! Local index
INTEGER (KIND=JPIM)          :: JPG            ! Global index
INTEGER (KIND=JPIM), POINTER :: ISORTL2G (:,:) !  
TYPE (IOFLDDESC)             :: YLFLDSC

REAL (KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('IO_SERV_RECV_MAP',0,ZHOOK_HANDLE)

IOFF = 0

! Retrieve field descriptor size
CALL IOFLDDESC_GROK_SIZE (IFLDS)

! Read header & check consistency
YLHG = TRANSFER (PBUF (IOFF+1:IOFF+NIO_SERV_HDRG_SIZE), YLHG)

IF (YLHG%YH1%CMAGIC /= CIO_SERV_HDR_MAGIC) &
  & CALL ABOR1 ('IO_SERV_RECV_MAP: DETECTED CORRUPTED MESSAGE')

! Select parameters
SELECT CASE (YLHG%YH1%IDOM)

  CASE (NIO_SERV_HDR_IDOM_FPA) 

    JPE        = YLHG%YH2%MYPROC
    ISORTL2G   => YDIOS%MODELPAR%IFPSORTL2G

  CASE (NIO_SERV_HDR_IDOM_MDL)

    IF (YLHG%YH2%ISSPEC > 0) THEN
      JPE        =  YLHG%YH2%MYSETW
      ISORTL2G   => YDIOS%MODELPAR%ISPSORTL2G
    ELSE
      JPE        = YLHG%YH2%MYPROC
      ISORTL2G   => YDIOS%MODELPAR%IGPSORTL2G
    ENDIF

  CASE DEFAULT

    CALL ABOR1 ('IO_SERV_RECV_MAP: UNEXPECTED DOMAIN')

END SELECT

! Get or create request
CALL IO_SERV_GET_REQ (YDIOS, YLREQ, YLHG)


! Prepare header
IF ((YLHG%YH2%IHASFLDSC > 0) .AND. (.NOT. YLREQ%LHDROK)) THEN
  YLHF%YH1       = YLHG%YH1
  YLHF%YH1%IPART = 0         ! Make it full field
ENDIF

! Init offset

IOFF = IOFF + NIO_SERV_HDRG_SIZE + YLHG%IPAD

! Decode field data

DO JFLD = 1, YLHG%YH2%NFLDS

  IOFF_GA = (YLHG%YH2%NSIZEG+NIO_SERV_HDRF_SIZE)*(JFLD-1)
  IOFF_GH = IOFF_GA
  IOFF_GD = IOFF_GA+NIO_SERV_HDRF_SIZE

! Retrieve field descriptors if present in message
  IF (YLHG%YH2%IHASFLDSC > 0) THEN

! Skip if field descriptors were already read

    IF (YLREQ%LHDROK) THEN

      IF (YDIOS%LFLDDESC_UNIQ) &
     & CALL ABOR1 ('IO_SERV_RECV_MAP: UNEXPECTED MULTIPLE FIELD DESCRIPTORS')

      IF (YDIOS%LFLDDESC_CHECK) THEN

        YLFLDSC = TRANSFER (PBUF (IOFF+1:IOFF+IFLDS), YLFLDSC)
        YLHF    = TRANSFER (YLREQ%ZFLBUF (IOFF_GH+1:IOFF_GH+NIO_SERV_HDRF_SIZE), YLHF)

        IF (YLFLDSC /= YLHF%YFLDSC) THEN
          WRITE (*, *) YLFLDSC
          WRITE (*, *) YLHF%YFLDSC
          CALL ABOR1 ('IO_SERV_RECV_MAP: INCONSISTENT FIELD HEADERS')
        ENDIF

      ENDIF

    ELSE

! Unpack field descriptor
      YLHF%YFLDSC = TRANSFER (PBUF (IOFF+1:IOFF+IFLDS), YLHF%YFLDSC)
     
      IF (YLHF%YFLDSC%CMAGIC /= CIOFLDDESC_MAGIC) &
     & CALL ABOR1 ('IO_SERV_RECV_MAP: DETECTED CORRUPTED MESSAGE')

! Pack field header
      YLREQ%ZFLBUF (IOFF_GH+1:IOFF_GH+NIO_SERV_HDRF_SIZE) = &
     & TRANSFER (YLHF, YLREQ%ZFLBUF (IOFF_GH+1:IOFF_GH+NIO_SERV_HDRF_SIZE))
      
    ENDIF

    IOFF = IOFF + IFLDS

  ENDIF

! Sort field values
  DO JPL = 1, YLHG%YH2%NSIZEL
    JPG = ISORTL2G (JPL, JPE)
    YLREQ%ZFLBUF (IOFF_GD+JPG) = PBUF (IOFF+JPL)
  ENDDO

  IOFF = IOFF + YLHG%YH2%NSIZEL

ENDDO

IF (IOFF /= SIZE (PBUF)) &
  & CALL ABOR1 ('IO_SERV_RECV_MAP: WRONG MESSAGE LENGTH')

! Update request
YLREQ%LHDROK = (YLREQ%LHDROK) .OR. (YLHG%YH2%IHASFLDSC > 0) ! Read descriptors
YLREQ%NSIZER = YLREQ%NSIZER + YLHG%YH2%NSIZEL               ! Receive values count


! If array is full, then pass to compress step
IF (YLREQ%NSIZER == YLREQ%YHDR%YH2%NSIZEG) THEN

  IF (.NOT. YLREQ%LHDROK) &
  & CALL ABOR1 ('IO_SERV_RECV_MAP: MISSING FIELD DESCRIPTORS')

  SELECT CASE (YLHG%YH1%IDOM)

    CASE (NIO_SERV_HDR_IDOM_FPA) 

      CALL IO_SERV_RECV_FULLPOS (YDIOS, YLREQ%ZFLBUF)

    CASE (NIO_SERV_HDR_IDOM_MDL)

      ALLOCATE (YLF)
      YLF%PAYLOAD%PBUF => YLREQ%ZFLBUF
      NULLIFY (YLREQ%ZFLBUF)

      CALL IO_SERV_FFIELD_FIFO_PUSH (YDIOS%IO_SERV_FFIFO, YLF, &
                                   & YDIOS%LUSE_MT_COMPRESS)
      NULLIFY (YLF)

    CASE DEFAULT

      CALL ABOR1 ('IO_SERV_RECV_MAP: UNEXPECTED DOMAIN')

  END SELECT

! Remove request from list

  CALL IO_SERV_DEL_REQ (YDIOS, YLREQ)

ENDIF


IF (LHOOK) CALL DR_HOOK('IO_SERV_RECV_MAP',1,ZHOOK_HANDLE)

END SUBROUTINE IO_SERV_RECV_MAP
