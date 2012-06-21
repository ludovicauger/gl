SUBROUTINE FPTSA_DIR(PSCA,PVOR,PDIV,PUMEAN,PVMEAN)

!**** *FPTSA_DIR * - Full-Pos Transfer Spectral Array - Direct

!     Purpose
!     -------
!       To transfer spectral arrays out of transforms to the post-processing 
!       spectral array.

!**   Interface.  CALL FPTSA_DIR(...)
!     ---------- 

!     Explicit arguments : 
!     --------------------
!        PSCA   : scalar fields
!        PVOR   : vorticity fields
!        PDIV   : divergence fields
!        PUMEAN : U - mean wind (for LAM)
!        PVMEAN : V - mean wind (for LAM)

!     Externals.
!     ----------
!       None.

!     Reference.
!     ----------
!        Fullpos technical & users guide.

!     Author.
!     -------
!        Ryad El Khatib *METEO-FRANCE*


!     Modifications.
!     --------------
!        Original : 03-02-11 From TRANSDIR_FP
!     ------------------------------------------------------------------

#include "tsmbkind.h"


IMPLICIT NONE

REAL_B, INTENT (IN) :: PSCA(:,:)
REAL_B, INTENT (IN) :: PVOR(:,:)
REAL_B, INTENT (IN) :: PDIV(:,:)

REAL_B, INTENT (IN), OPTIONAL :: PUMEAN(:), PVMEAN(:)

END SUBROUTINE FPTSA_DIR
