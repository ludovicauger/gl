SUBROUTINE EPRFI1B1(KM,PFFT,PSPEC)
!ifdef DOC
!
!**** *EPRFI1B* - Prepare spectral fields for inverse meridional FFT
!
!     Purpose.
!     --------
!        To extract the spectral fields for a specific zonal wavenumber
!
!**   Interface.
!     ----------
!        *CALL* *EPRFI1B1(...)*
!
!        Explicit arguments :  KM     - zonal wavenumber
!        ------------------    PFFT   - spectral components for transform
!                              PSPEC  - spectral array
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
!        ECMWF Research Department documentation of the IFS
!
!     Author.
!     -------
!        Patrick Le Moigne: CNRM/GMAP. from prfi1b of Arpege/IFS
!
!     Modifications.
!     --------------
!        Original : 96-05-20
!     ------------------------------------------------------------------
!endif
!
#include "tsmbkind.h"

USE YEMDIM   , ONLY : NDGLSUR
!

IMPLICIT NONE
INTEGER_M,INTENT(IN) :: KM
REAL_B :: PFFT(NDGLSUR,2)
REAL_B :: PSPEC(:)
!
END SUBROUTINE EPRFI1B1
