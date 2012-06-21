SUBROUTINE EPRFI1B(KM,PFFT,KSTART,KDIM,PSPEC,KFIRST,KLAST)

#include "tsmbkind.h"

USE YEMDIM   , ONLY : NDGLSUR
USE YEMLAP   , ONLY : NCPL2M   ,NESM0

#ifdef DOC

!**** *EPRFI1B* - Prepare spectral fields for inverse meridional FFT

!     Purpose.
!     --------
!        To extract the spectral fields for a specific zonal wavenumber

!**   Interface.
!     ----------
!        *CALL* *EPRFI1B(...)*

!        Explicit arguments :  KM     - zonal wavenumber
!        ------------------    PFFT   - spectral components for transform
!                              PSPEC  - spectral array
!                              KFIRST - first field
!                              KLAST  - last field


!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Patrick Le Moigne: from prfi1b of Arpege/IFS. CNRM/GMAP/EXT

!     Modifications.
!     --------------
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER_M,INTENT(IN) :: KM,KFIRST,KLAST,KSTART,KDIM
REAL_B :: PFFT(KDIM,NDGLSUR)
REAL_B :: PSPEC(:,:)
END SUBROUTINE EPRFI1B
