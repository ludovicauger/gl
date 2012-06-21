SUBROUTINE EPRFI1(KM,PFFT,PSPVOR,PSPDIV,PSPHV,PSPSV,PSPSP,&
                 &PSPEVELT)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFTHER   ,NFPASS   ,NLEI2
USE YEMDIM   , ONLY : NDGLSUR
USE YOMCT0   , ONLY : LRUBC

#ifdef DOC

!**** *EPRFI1* - Prepare spectral fields for inverse meridional FFT

!     Purpose.
!     --------
!        To extract the spectral fields for a specific zonal wavenumber

!**   Interface.
!     ----------
!        *CALL* *EPRFI1(KM,PFFT,PSPVOR,PSPDIV,PSPHV,
!                      PSPSV,PSPSP)

!        Explicit arguments :  KM     - zonal wavenumber
!        ------------------    PFFT   - spectral components for transform
!                              PSPVOR - vorticity
!                              PSPDIV - divergence
!                              PSPHV  - thermodynamic variables
!                              PSPSV  - passiv scalar variables
!                              PSPSP  - surface pressure
!                              PSPEVELT - eta dot_top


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
!        Patrick Le Moigne: from prfi1 of Arpege/IFS

!     Modifications.
!     --------------
!        Original : 96-05-20
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER_M,INTENT(IN) :: KM
REAL_B :: PFFT(NDGLSUR,NLEI2)
REAL_B :: PSPVOR(:,:)  ,PSPDIV(:,:)
REAL_B :: PSPHV (:,:,:),PSPSV (:,:,:)
REAL_B :: PSPSP (:)    ,PSPEVELT(:)
END SUBROUTINE EPRFI1
