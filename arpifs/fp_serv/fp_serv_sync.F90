SUBROUTINE FP_SERV_SYNC(YDRIP,YDFPS,KTYPE,CDNAME,LDSTOP)

!**** *FP_SERV_SYNC*  - Send a sync signal to the FP server

!**   Interface.
!     ----------
!        *CALL* *FP_SERV_SYNC (YDFPS, KTYPE)

!        Explicit arguments :
!        --------------------
!        YDFPS : io_serv struct
!        KTYPE : signal type

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO-FRANCE*
!      Original : 06-06-2013

!     Modifications.
!     --------------
!      P. Marguinaud : 10-10-2014 : Do not access model structures anymore 
!                                   (this caused the IO server to fail)

USE YOMRIP         , ONLY : TRIP
USE PARKIND1,        ONLY : JPIM, JPRB
USE YOMHOOK,         ONLY : LHOOK, DR_HOOK
USE YOMFP_SERV,      ONLY : FP_SERV,               &
                          & NFP_SERV_SYN_TYPE_CLO, &
                          & NFP_SERV_SYN_TYPE_STO
USE YOMIO_SERV_HDR,  ONLY : NIO_SERV_HDR_TYPE_CLO, &
                          & NIO_SERV_HDR_TYPE_STO

IMPLICIT NONE

TYPE(TRIP)          ,INTENT(INOUT)  :: YDRIP
TYPE (FP_SERV),      INTENT (INOUT) :: YDFPS
INTEGER (KIND=JPIM), INTENT (IN)    :: KTYPE
CHARACTER (LEN=*),   INTENT (IN)    :: CDNAME
LOGICAL, OPTIONAL,   INTENT (IN)    :: LDSTOP

#include "io_serv_sync.intfb.h"
#include "abor1.intfb.h"

INTEGER (KIND=JPIM) :: ITYPE_IO_SERV
INTEGER (KIND=JPIM) :: INSETH, INSETV, IISETH, IISETV

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK ('FP_SERV_SYNC',0,ZHOOK_HANDLE)

SELECT CASE (KTYPE)
  CASE (NFP_SERV_SYN_TYPE_CLO)
    ITYPE_IO_SERV = NIO_SERV_HDR_TYPE_CLO
  CASE (NFP_SERV_SYN_TYPE_STO)
    ITYPE_IO_SERV = NIO_SERV_HDR_TYPE_STO
  CASE DEFAULT
    CALL ABOR1 ('FP_SERV_SYNC: UNEXPECTED KTYPE')
END SELECT 

INSETH = SIZE (YDFPS%YIOS_SP_CL, 1)
INSETV = SIZE (YDFPS%YIOS_SP_CL, 2)

DO IISETH = 1, INSETH
  DO IISETV = 1, INSETV
    CALL IO_SERV_SYNC(YDFPS%YIOS_SP_CL(IISETH,IISETV),ITYPE_IO_SERV,CDNAME,LDSTOP,YDRIP)
  ENDDO
ENDDO

INSETH = SIZE (YDFPS%YIOS_GP_CL, 1)
INSETV = SIZE (YDFPS%YIOS_GP_CL, 2)

DO IISETH = 1, INSETH
  DO IISETV = 1, INSETV
    CALL IO_SERV_SYNC(YDFPS%YIOS_GP_CL(IISETH,IISETV),ITYPE_IO_SERV,CDNAME,LDSTOP,YDRIP=YDRIP)
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK ('FP_SERV_SYNC',1,ZHOOK_HANDLE)

END SUBROUTINE FP_SERV_SYNC

