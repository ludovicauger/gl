SUBROUTINE WRSFX(KNUMER)

!**** * WRSFX  * - ROUTINE TO EXTRACT AND WRITE SURFEX FIELDS

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!        *CALL* *WRSFX*

!     EXPLICIT ARGUMENTS :
!     --------------------
!         KNUMER : logical unit number of the file

!     IMPLICIT ARGUMENTS :
!     --------------------
!        COMMON  YOMGFU

!     METHOD.
!     -------
!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        METEO-FRANCE/CNRM/GMAP

!     AUTHOR.
!     -------
!      PHILIPPE MARGUINAUD
!      ORIGINAL : 27-06-2011

!     MODIFICATIONS.
!     --------------
!        -----------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMMP     ,ONLY : MYPROC
USE YOMLUN    ,ONLY : NULOUT

USE MODD_IO_SURF_ARO, ONLY : SURFEX_FIELD_BUF_GET2DF,        &
                           & SURFEX_FIELD_BUF_WRITE_MISC,    &
                           & SURFEX_FIELD_BUF_DUMP,          &
                           & SURFEX_FIELD_BUF_GET,           &
                           & YSURFEX_CACHE_OUT

USE MODD_SURF_PAR, ONLY : XUNDEF

IMPLICIT NONE

INTEGER (KIND=JPIM), INTENT(IN) :: KNUMER 

REAL (KIND=JPRB),    POINTER :: ZREAL(:,:)
CHARACTER (LEN=4),   POINTER :: CLPREF(:)
CHARACTER (LEN=16),  POINTER :: CLSUFF(:)
INTEGER (KIND=JPIM), POINTER :: ILEV(:)

#include "wrgp2fa.intfb.h"

REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM) :: IFNUM


!     ---------------------------------------------------------------

!*       1.  PREPARATIONS

IF (LHOOK) CALL DR_HOOK('WRSFX',0,ZHOOK_HANDLE)

IF (.TRUE.) THEN
WRITE (NULOUT, *) "WRSFX: -- START SURFEX OUT -- "
CALL SURFEX_FIELD_BUF_DUMP (YSURFEX_CACHE_OUT, LDVAL=.TRUE., KUNIT=NULOUT)
WRITE (NULOUT, *) "WRSFX: -- END SURFEX OUT -- "
ENDIF

CALL SURFEX_FIELD_BUF_GET2DF (YSURFEX_CACHE_OUT, ZREAL, CLPREF, ILEV, CLSUFF)

IFNUM = SIZE (ZREAL, 2)

CALL WRGP2FA (ZREAL, CLPREF, ILEV, CLSUFF, IFNUM, KNUMER, PUNDEF=XUNDEF)

IF (MYPROC == 1) THEN
  CALL SURFEX_FIELD_BUF_WRITE_MISC (YSURFEX_CACHE_OUT, KNUMER)
ENDIF

!     ----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRSFX',1,ZHOOK_HANDLE)
END SUBROUTINE WRSFX


