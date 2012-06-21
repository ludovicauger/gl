SUBROUTINE EPRFI1(KM,PFFT,PSPVOR,PSPDIV,PSPHV,PSPSV,PSPSP,&
                 &PSPEVELT)
!ifdef DOC
!
!**** *EPRFI1* - Prepare spectral fields for inverse meridional FFT
!
!     Purpose.
!     --------
!        To extract the spectral fields for a specific zonal wavenumber
!
!**   Interface.
!     ----------
!        *CALL* *EPRFI1(KM,PFFT,PSPVOR,PSPDIV,PSPHV,
!                      PSPSV,PSPSP)
!
!        Explicit arguments :  KM     - zonal wavenumber
!        ------------------    PFFT   - spectral components for transform
!                              PSPVOR - vorticity
!                              PSPDIV - divergence
!                              PSPHV  - thermodynamic variables
!                              PSPSV  - passiv scalar variables
!                              PSPSP  - surface pressure
!                              PSPEVELT- d eta/ d t (dp/d eta)_top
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
!        Patrick Le Moigne: from prfi1 of Arpege/IFS
!
!     Modifications.
!     --------------
!        Original : 96-05-20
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
REAL_B :: PSPSP (:)    ,PSPEVELT(:)
!
END SUBROUTINE EPRFI1
