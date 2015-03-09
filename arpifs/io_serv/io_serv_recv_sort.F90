SUBROUTINE IO_SERV_RECV_SORT (YDIOS, PBUF, YDHG, KFLDDOM, KFLDOFF, YDFLDSC, PFLBUFR)

!**** *IO_SERV_RECV_SORT*  - Receive model data and recreate whole fields

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO FRANCE*
!      Original : 09-11-2012

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK, ONLY : LHOOK, DR_HOOK

USE YOMIO_SERV, ONLY : IO_SERV
USE YOMIO_SERV_HDR, ONLY : IO_SERV_HDRG,           &
                         & IO_SERV_HDRF,           &
                         & IO_SERV_THAW_HDRG,      &
                         & IO_SERV_THAW_HDRF,      &
                         & NIO_SERV_HDR_IDOM_MDL,  &
                         & NIO_SERV_HDR_IDOM_FPA,  &
                         & NIO_SERV_HDRG_SIZE,     &
                         & NIO_SERV_HDRF_SIZE,     &
                         & CIO_SERV_HDR_MAGIC

USE YOMIO_SERV_REQ, ONLY : IO_SERV_REQ

USE IOFLDDESC_MOD, ONLY : IOFLDDESC,               &
                        & OPERATOR (/=),           &
                        & NIOFLDDESC_SIZE,         &
                        & IOFLDDESC_THAW,          &
                        & CIOFLDDESC_MAGIC

IMPLICIT NONE

TYPE (IO_SERV),                INTENT (INOUT) :: YDIOS
REAL (KIND=JPRB),              INTENT (IN)    :: PBUF (:)
TYPE (IO_SERV_HDRG),           INTENT (OUT)   :: YDHG
INTEGER (KIND=JPIM), POINTER                  :: KFLDDOM (:)
INTEGER (KIND=JPIM), POINTER                  :: KFLDOFF (:)
TYPE (IOFLDDESC),    POINTER                  :: YDFLDSC (:)
REAL (KIND=JPRB),    POINTER                  :: PFLBUFR (:)

#include "io_serv_get_req.intfb.h"
#include "io_serv_del_req.intfb.h"
#include "io_serv_expfph.intfb.h"
#include "io_serv_log.intfb.h"
#include "abor1.intfb.h"

INTEGER (KIND=JPIM)          :: IOFF
INTEGER (KIND=JPIM)          :: IOFF_GA        ! Current offset
TYPE (IO_SERV_HDRF)          :: YLHF           ! Field header
INTEGER (KIND=JPIM)          :: IFLDS          ! Field descriptor size
INTEGER (KIND=JPIM)          :: JFLD           ! Field index
INTEGER (KIND=JPIM)          :: JDOM           ! Number of domain (model=1,fullpos>=1)
TYPE (IO_SERV_REQ),  POINTER :: YLREQ          ! Request
INTEGER (KIND=JPIM)          :: JPE            ! Processing element
INTEGER (KIND=JPIM)          :: JPL            ! Local index
INTEGER (KIND=JPIM)          :: JPG            ! Global index
INTEGER (KIND=JPIM), POINTER :: ISORTL2G (:,:) !  
CHARACTER (LEN=64)           :: CLMESS

REAL (KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('IO_SERV_RECV_SORT',0,ZHOOK_HANDLE)


IOFF = 0

! Retrieve field descriptor size
IFLDS = NIOFLDDESC_SIZE

! Read header & check consistency
YDHG = IO_SERV_THAW_HDRG (PBUF (IOFF+1:IOFF+NIO_SERV_HDRG_SIZE))

IF (YDHG%YH1%CMAGIC /= CIO_SERV_HDR_MAGIC) &
  & CALL ABOR1 ('IO_SERV_RECV_SORT: DETECTED CORRUPTED MESSAGE')

! Select parameters
SELECT CASE (YDHG%YH1%IDOM)

  CASE (NIO_SERV_HDR_IDOM_FPA) 

    JPE        = YDHG%YH2%MYPROC
    ISORTL2G   => YDIOS%MODELPAR%IFPSORTL2G
    JDOM       = YDIOS%MODELPAR%NFPDOM

  CASE (NIO_SERV_HDR_IDOM_MDL)

    IF (YDHG%YH2%ISSPEC > 0) THEN
      JPE        =  YDHG%YH2%MYSETW
      ISORTL2G   => YDIOS%MODELPAR%ISPSORTL2G
    ELSE
      JPE        = YDHG%YH2%MYPROC
      ISORTL2G   => YDIOS%MODELPAR%IGPSORTL2G
    ENDIF
    JDOM = 1

  CASE DEFAULT

    CALL ABOR1 ('IO_SERV_RECV_SORT: UNEXPECTED DOMAIN')

END SELECT

! Get or create request
CALL IO_SERV_GET_REQ (YDIOS, YLREQ, YDHG)

! Prepare header
IF ((YDHG%YH2%IHASFLDSC > 0) .AND. (.NOT. YLREQ%LHDROK)) THEN
  YLHF%YH1 = YDHG%YH1
ENDIF

! Init offset

IOFF = IOFF + NIO_SERV_HDRG_SIZE + YDHG%IPAD

! Decode field data

DO JFLD = 1, YDHG%YH2%NFLDS

  IOFF_GA = YLREQ%IFLOFF (JFLD) 

! Retrieve field descriptors if present in message
  IF (YDHG%YH2%IHASFLDSC > 0) THEN

! Skip if field descriptors were already read

    IF (YLREQ%LHDROK) THEN

      IF (YDIOS%LFLDDESC_UNIQ) &
     & CALL ABOR1 ('IO_SERV_RECV_SORT: UNEXPECTED MULTIPLE FIELD DESCRIPTORS')

      IF (YDIOS%LFLDDESC_CHECK) THEN

        YLHF = IO_SERV_THAW_HDRF (YLREQ%ZFLBUF (IOFF_GA+1:IOFF_GA+NIO_SERV_HDRF_SIZE))

        IF (YLREQ%YFLDSC (JFLD) /= YLHF%YFLDSC) THEN
          WRITE (*, *) YLREQ%YFLDSC (JFLD)
          WRITE (*, *) YLHF%YFLDSC
          CALL ABOR1 ('IO_SERV_RECV_SORT: INCONSISTENT FIELD HEADERS')
        ENDIF

      ENDIF

    ELSE

! Unpack field descriptor
      YLREQ%YFLDSC (JFLD) = IOFLDDESC_THAW (PBUF (IOFF+1:IOFF+IFLDS))
     
      IF (YLREQ%YFLDSC (JFLD)%CMAGIC /= CIOFLDDESC_MAGIC) &
     & CALL ABOR1 ('IO_SERV_RECV_SORT: DETECTED CORRUPTED MESSAGE')

    ENDIF

    IOFF = IOFF + IFLDS

  ENDIF

! Sort field values
  DO JPL = 1, YDHG%YH2%NSIZEL
    JPG = ISORTL2G (JPL, JPE)
    YLREQ%ZFLBUF (IOFF_GA+JPG) = PBUF (IOFF+JPL)
  ENDDO

  IOFF = IOFF + YDHG%YH2%NSIZEL

ENDDO

IF (IOFF /= SIZE (PBUF)) &
  & CALL ABOR1 ('IO_SERV_RECV_SORT: WRONG MESSAGE LENGTH')

! Update request
YLREQ%LHDROK = (YLREQ%LHDROK) .OR. (YDHG%YH2%IHASFLDSC > 0) ! Read descriptors
YLREQ%NSIZER = YLREQ%NSIZER + YDHG%YH2%NSIZEL               ! Receive values count
YLREQ%NSIZED = YLREQ%NSIZED + SIZE (PBUF)


! If array is full, then pass to compress step
IF (YLREQ%NSIZER == YLREQ%YHDR%YH2%NSIZEG) THEN

  IF (.NOT. YLREQ%LHDROK) &
  & CALL ABOR1 ('IO_SERV_RECV_SORT: MISSING FIELD DESCRIPTORS')

  PFLBUFR => YLREQ%ZFLBUF
  YDFLDSC => YLREQ%YFLDSC
  KFLDOFF => YLREQ%IFLOFF
  NULLIFY (YLREQ%ZFLBUF, YLREQ%YFLDSC, YLREQ%IFLOFF)

  ALLOCATE (KFLDDOM (SIZE (YDFLDSC)))
  KFLDDOM = 0

  SELECT CASE (YDHG%YH1%IDOM)

    CASE (NIO_SERV_HDR_IDOM_FPA) 

      CALL IO_SERV_EXPFPH (YDIOS, KFLDDOM, KFLDOFF, YDFLDSC)

    CASE (NIO_SERV_HDR_IDOM_MDL)

    CASE DEFAULT

      CALL ABOR1 ('IO_SERV_RECV_SORT: UNEXPECTED DOMAIN')

  END SELECT

  IF (YDIOS%LDBUG) THEN
    WRITE (CLMESS, '("recv size=""",I14.14,"""")') YLREQ%NSIZED
    CALL IO_SERV_LOG (YDIOS, CLMESS, 3_JPIM)  
  ENDIF

! Remove request from list

  CALL IO_SERV_DEL_REQ (YDIOS, YLREQ)

ENDIF


IF (LHOOK) CALL DR_HOOK('IO_SERV_RECV_SORT',1,ZHOOK_HANDLE)

END SUBROUTINE IO_SERV_RECV_SORT

