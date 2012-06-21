SUBROUTINE EPRFI1AD(KM,PFFT,PSPVOR,PSPDIV,PSPHV,PSPSV,PSPSP)
!ifdef DOC
!
!**** *EPRFI1AD* Prepare spectral fields for inverse meridional FFT - adjoint
!
!     Purpose.
!     --------
!        To extract the spectral fields for a specific zonal wavenumber
!
!**   Interface.
!     ----------
!        *CALL* *EPRFI1AD(KM,PFFT,PSPVOR,PSPDIV,PSPHV,PSPSV,PSPSP)
!
!        Explicit arguments :  KM     - zonal wavenumber
!        ------------------    PFFT   - spectral components for transform
!                              PSPVOR - vorticity
!                              PSPDIV - divergence
!                              PSPHV  - thermodynamic variables
!                              PSPSV  - passiv scalar variables
!                              PSPSP  - surface pressure
!
!
!        Implicit arguments :  None.
!        --------------------
!
!     Method.
!     -------
!
!     Externals.   EPRFI1BAD - specific interface routine
!     ----------
!
!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation on TL and AD
!
!     Author.
!     -------
!        Andras Horanyi CNRM/GMAP/EXT: from EPRFI1 of ALADIN
!
!     Modifications.
!     --------------
!        Original : 96-08-12
!     ------------------------------------------------------------------
!endif
!
#include "tsmbkind.h"

USE YOMDIM   , ONLY : NLEI2
USE YEMDIM   , ONLY : NDGLSUR
!

IMPLICIT NONE
INTEGER_M,INTENT(IN) :: KM
REAL_B :: PFFT(NDGLSUR,NLEI2)
REAL_B :: PSPVOR(:,:)  ,PSPDIV(:,:)
REAL_B :: PSPHV (:,:,:),PSPSV (:,:,:)
REAL_B :: PSPSP (:)
!
! === END OF INTERFACE BLOCK ===
END SUBROUTINE EPRFI1AD
