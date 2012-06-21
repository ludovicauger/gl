SUBROUTINE FPTSA_INV(PSCA,PVOR,PDIV,PUMEAN,PVMEAN)

!**** *FPTSA_INV * - Full-Pos Transfer Spectral Array - Inverse

!     Purpose
!     -------
!       To transfer the post-processing spectral array into the spectral
!       transforms arrays.

!**   Interface.  CALL FPTSA_INV(...)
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
!        None.

!     Reference.
!     ----------
!        Fullpos technical & users guide.

!     Author.
!     -------
!        Ryad El Khatib *METEO-FRANCE*


!     Modifications.
!     --------------
!        Original : 03-02-11 From TRANSINV_FP
!     ------------------------------------------------------------------

#include "tsmbkind.h"


IMPLICIT NONE

REAL_B, INTENT (IN) :: PSCA(:,:)
REAL_B, INTENT (IN) :: PVOR(:,:)
REAL_B, INTENT (IN) :: PDIV(:,:)

REAL_B, INTENT (IN), OPTIONAL :: PUMEAN(:), PVMEAN(:)

END SUBROUTINE FPTSA_INV
