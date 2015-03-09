SUBROUTINE SUSPGPG(PFPDAT,KPARAM)

!**** *SUSPGPG*  - Initialize some upper air gridpoint fields from
!                  spectral GRIB.

!     Purpose.
!     --------
!           Initialize the some upper air gridpoint fields of the model
!           from spectral GRIB file(s)

!**   Interface.
!     ----------
!        *CALL* *SUSPGPG(.....)*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.  SPEREE - spectral to grid-point transform
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud *ECMWF*
!      Original : 94-06-13

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad (Jan 2010): remove useless variables.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMGFL   , ONLY : YRGFL
USE YOMMP    , ONLY : YRMP
USE YOM_YGFL , ONLY : YGFL

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB),INTENT(IN)       :: PFPDAT(YRDIMV%NFLEVL,YRDIM%NSPEC2)
INTEGER(KIND=JPIM),INTENT(IN)    :: KPARAM 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) ::  IPT,JGFL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "inv_trans.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUSPGPG',0,ZHOOK_HANDLE)
ASSOCIATE(NUMFLDS=>YGFL%NUMFLDS, YCOMP=>YGFL%YCOMP, &
 & NPROMA=>YRDIM%NPROMA, NRESOL=>YRDIM%NRESOL, NSPEC2=>YRDIM%NSPEC2, &
 & NFLEVL=>YRDIMV%NFLEVL, &
 & GFL=>YRGFL%GFL, &
 & NBSETLEV=>YRMP%NBSETLEV)
!     ------------------------------------------------------------------

!*       1.  CONVERT TO GRIDPOINT SPACE.
!            ---------------------------

DO JGFL=1,NUMFLDS
  IF(KPARAM == YCOMP(JGFL)%IGRBCODE) THEN
    IPT=YCOMP(JGFL)%MP
    EXIT
  ENDIF
ENDDO
CALL INV_TRANS(PSPSCALAR=PFPDAT,KRESOL=NRESOL,KPROMA=NPROMA,KVSETSC=NBSETLEV,&
 & PGP=GFL(:,:,IPT,:))  

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUSPGPG',1,ZHOOK_HANDLE)
END SUBROUTINE SUSPGPG

