SUBROUTINE ETRANSINV_JBTOMODELAD (PSPEC,PREEL)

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

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM     , ONLY : NPROMA, NSPEC2
USE YOMDIMV    , ONLY : NFLSUR
USE YOMMP      , ONLY : NBSETLEV

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPEC(NFLSUR,NSPEC2)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREEL(:,:,:) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

INTERFACE
#include "einv_transad.h"
END INTERFACE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ETRANSINV_JBTOMODELAD',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!     Transform to grid space
CALL EINV_TRANSAD (PSPSCALAR=PSPEC(:,:), PGP=PREEL(:,:,:),  &
                  & KVSETSC=NBSETLEV, KPROMA=NPROMA)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ETRANSINV_JBTOMODELAD',1,ZHOOK_HANDLE)
END SUBROUTINE ETRANSINV_JBTOMODELAD
