SUBROUTINE ETRANSINV_JBTOMODELAD(YDGEOMETRY,PSPEC,PREEL)

!**** *ETRANSINV_JBTOMODELAD * - Inverse transforms for Jb field

!     Purpose.  Perform inverse transforms for Jb field
!     --------

!**   Interface.  CALL ETRANSINV_JBTOMODELAD
!     ---------- 

!     Explicit arguments : 
!     --------------------

!        PSPEC    (input)   - Spectral input array
!        PREEL    (ouput)   - Grid point output array   

!     Externals.
!     ----------
!     EINV_TRANSAD - inverse transform (TRANS library)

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
!        B. Bochenek (Apr 2015): Phasing: move some variables.
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK


!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(IN)       :: YDGEOMETRY
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPEC(YDGEOMETRY%YRDIMV%NFLSUR,YDGEOMETRY%YRDIM%NSPEC2)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREEL(:,:,:) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "einv_transad.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ETRANSINV_JBTOMODELAD',0,ZHOOK_HANDLE)

ASSOCIATE(NFLSUR=>YDGEOMETRY%YRDIMV%NFLSUR, &
 & NSPEC2=>YDGEOMETRY%YRDIM%NSPEC2, NPROMA=>YDGEOMETRY%YRDIM%NPROMA, &
 & NBSETLEV=>YDGEOMETRY%YRMP%NBSETLEV, NRESOL=>YDGEOMETRY%YRDIM%NRESOL)
!     ------------------------------------------------------------------

!     Transform to grid space
CALL EINV_TRANSAD (PSPSCALAR=PSPEC(:,:), PGP=PREEL(:,:,:),&
                  & KVSETSC=YDGEOMETRY%YRMP%NBSETLEV, KRESOL=NRESOL, KPROMA=YDGEOMETRY%YRDIM%NPROMA)

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ETRANSINV_JBTOMODELAD',1,ZHOOK_HANDLE)
END SUBROUTINE ETRANSINV_JBTOMODELAD
