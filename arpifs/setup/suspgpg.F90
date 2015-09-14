SUBROUTINE SUSPGPG(YDGEOMETRY,YDGFL,PFPDAT,KPARAM)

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
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGFL   , ONLY : TGFL
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOM_YGFL , ONLY : YGFL

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TGFL) , INTENT(INOUT) :: YDGFL
REAL(KIND=JPRB),INTENT(IN)       :: PFPDAT(YDGEOMETRY%YRDIMV%NFLEVL,YDGEOMETRY%YRDIM%NSPEC2)
INTEGER(KIND=JPIM),INTENT(IN)    :: KPARAM 
!     ------------------------------------------------------------------
INTEGER(KIND=JPIM) ::  IPT,JGFL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "inv_trans.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUSPGPG',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NUMFLDS=>YGFL%NUMFLDS, YCOMP=>YGFL%YCOMP, &
 & NPROMA=>YDDIM%NPROMA, NRESOL=>YDDIM%NRESOL, NSPEC2=>YDDIM%NSPEC2, &
 & NFLEVL=>YDDIMV%NFLEVL, &
 & GFL=>YDGFL%GFL, &
 & NBSETLEV=>YDMP%NBSETLEV)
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
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUSPGPG',1,ZHOOK_HANDLE)
END SUBROUTINE SUSPGPG

