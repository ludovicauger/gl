SUBROUTINE TRANSINV_JBTOMODELAD(YDGEOMETRY,PSPEC,PREEL)

!**** *TRANSINV_JBTOMODELAD * - Inverse transforms for Jb field

!     Purpose.  Perform inverse transforms for Jb field
!     --------

!**   Interface.  CALL TRANSINV_JBTOMODELAD
!     ---------- 

!     Explicit arguments : 
!     --------------------

!        PSPEC    (input)   - Spectral input array
!        PREEL    (ouput)   - Grid point output array   

!     Externals.
!     ----------
!     INV_TRANS - inverse transform (TRANS library)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Pierre BROUSSEAU

!     Modifications.
!     --------------
!        Original : 2001-08-16
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK

IMPLICIT NONE

!     Arguments

TYPE(GEOMETRY), INTENT(INOUT)     :: YDGEOMETRY
REAL(KIND=JPRB)   ,INTENT(OUT)    :: PSPEC(YDGEOMETRY%YRDIMV%NFLSUR,YDGEOMETRY%YRDIM%NSPEC2)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREEL(:,:,:) 
! === END OF INTERFACE BLOCK ===


REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "inv_transad.h"


!     ------------------------------------------------------------------

!     Get the grid definition

IF (LHOOK) CALL DR_HOOK('TRANSINV_JBTOMODELAD',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, NRESOL=>YDDIM%NRESOL, NSPEC2=>YDDIM%NSPEC2, &
 & NFLSUR=>YDDIMV%NFLSUR, &
 & NBSETLEV=>YDMP%NBSETLEV)

!     Transform to grid space

CALL INV_TRANSAD (PSPSCALAR=PSPEC(:,:), PGP=PREEL(:,:,:),  &
                  & KVSETSC=NBSETLEV, KRESOL=NRESOL, KPROMA=NPROMA)

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('TRANSINV_JBTOMODELAD',1,ZHOOK_HANDLE)
END SUBROUTINE TRANSINV_JBTOMODELAD
