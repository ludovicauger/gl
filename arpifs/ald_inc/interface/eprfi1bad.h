SUBROUTINE EPRFI1BAD(KM,PFFT,PSPEC,KFIRST,KLAST)
!ifdef DOC
!
!**** *EPRFI1BAD* Prepare spectral fields for inverse meridional FFT - adjoint
!
!     Purpose.
!     --------
!        To extract the spectral fields for a specific zonal wavenumber
!
!**   Interface.
!     ----------
!        *CALL* *EPRFI1BAD(...)*
!
!        Explicit arguments :  KM     - zonal wavenumber
!        ------------------    PFFT   - spectral components for transform
!                              PSPEC  - spectral array
!                              KFIRST - first field
!                              KLAST  - last field
!
!
!        Implicit arguments :  None.
!        --------------------
!
!     Method.
!     -------
!
!     Externals.   None.
!     ----------
!
!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation on TL and AD
!
!     Author.
!     -------
!        Andras Horanyi CNRM/GMAP/EXT: from eprfi1b of ALADIN
!
!     Modifications.
!     --------------
!           Original: 96-08-12
!     ------------------------------------------------------------------
!endif
!
#include "tsmbkind.h"

USE YEMDIM   , ONLY : NDGLSUR
!

IMPLICIT NONE
INTEGER_M,INTENT(IN) :: KM,KFIRST,KLAST
REAL_B :: PFFT(NDGLSUR,2*(KLAST-KFIRST+1))
REAL_B :: PSPEC(:,:)
!
! === END OF INTERFACE BLOCK ===
END SUBROUTINE EPRFI1BAD
