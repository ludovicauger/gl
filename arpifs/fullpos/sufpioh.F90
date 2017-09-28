SUBROUTINE SUFPIOH(YDFPGEOMETRY,YDFPVAB,YDFPIOH)

!**** *SUFPIOH*  - INITIALIZE FULLPOS I/O PARAMETERS

!     PURPOSE.
!     --------
!          INITIALIZE INPUT/OUTPUT FULLPOS FILENAMES
!          INITIALIZE FA OR GRIB FILE SPECIFIC PARAMETERS FOR FULLPOS FILES

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPIOH*

!        EXPLICIT ARGUMENTS
!        --------------------

!        IMPLICIT ARGUMENTS
!        --------------------
!        NONE.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 20-Sep-2017 from subfpos

!     MODIFICATIONS.
!     --------------
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM    ,JPRB
USE YOMHOOK   ,ONLY : LHOOK   ,DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LARPEGEF
USE YOMFPGEOMETRY, ONLY : TFPGEOMETRY
USE YOMVERT  , ONLY : TVAB
USE YOMFPOP      , ONLY : TFPIOH
                        
IMPLICIT NONE           
                        
TYPE(TFPGEOMETRY)  ,INTENT(IN)  :: YDFPGEOMETRY
TYPE(TVAB)         ,INTENT(IN)  :: YDFPVAB
TYPE(TFPIOH)       ,INTENT(OUT) :: YDFPIOH

INTEGER(KIND=JPIM) :: J, IFPDOM

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "sufpoph.intfb.h"
#include "sufpgrib.intfb.h"

#include "abor1.intfb.h"
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFPIOH',0,ZHOOK_HANDLE)

IFPDOM=SIZE(YDFPGEOMETRY%YFPUSERGEO)

ALLOCATE(YDFPIOH%YFPOPH(IFPDOM))
ALLOCATE(YDFPIOH%YFPOFN(IFPDOM))

IF (LARPEGEF) THEN
  ! INITIALIZE PARAMETERS FOR FA ENCODING 
  DO J=1,IFPDOM
    WRITE(UNIT=NULOUT,FMT='('' I/O PARAMETERS FOR OUTPUT DOMAIN '',I2,'' : '')'), J
    CALL SUFPOPH(YDFPGEOMETRY%YFPUSERGEO(J),YDFPVAB,J,YDFPIOH%YFPOPH(J),YDFPIOH%YFPOFN(J))
    WRITE(UNIT=NULOUT,FMT='('' '')')
  ENDDO
ELSE
  ! INITIALIZE PARAMETERS FOR GRIB ENCODING 
  IF (IFPDOM > 1) THEN
    CALL ABOR1('SUFPIOH : SUFPGRIB NOT READY FOR MULTI-DOMAINS')
  ENDIF
  WRITE(UNIT=NULOUT,FMT='('' I/O PARAMETERS FOR OUTPUT DOMAIN : '')')
  CALL SUFPGRIB(YDFPGEOMETRY%YFPGEO,IFPDOM,YDFPGEOMETRY%YFPUSERGEO,YDFPIOH%YFPOFN)
  WRITE(UNIT=NULOUT,FMT='('' '')')
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFPIOH',1,ZHOOK_HANDLE)

END SUBROUTINE SUFPIOH
