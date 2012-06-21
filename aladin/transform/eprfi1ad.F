      SUBROUTINE EPRFI1AD(KM,PFFT,PSPVOR,PSPDIV,PSPHV,PSPSV,PSPSP)

      USE YOMDIM   , ONLY : NFLEVL   ,NFTHER   ,NFPASS   ,NLEI2
      USE YEMDIM   , ONLY : NDGLSUR

#ifdef DOC

!**** *EPRFI1AD* Prepare spectral fields for inverse meridional FFT - adjoint

!     Purpose.
!     --------
!        To extract the spectral fields for a specific zonal wavenumber

!**   Interface.
!     ----------
!        *CALL* *EPRFI1AD(KM,PFFT,PSPVOR,PSPDIV,PSPHV,PSPSV,PSPSP)

!        Explicit arguments :  KM     - zonal wavenumber
!        ------------------    PFFT   - spectral components for transform
!                              PSPVOR - vorticity
!                              PSPDIV - divergence
!                              PSPHV  - thermodynamic variables
!                              PSPSV  - passiv scalar variables
!                              PSPSP  - surface pressure


!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   EPRFI1BAD - specific interface routine
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation on TL and AD

!     Author.
!     -------
!        Andras Horanyi CNRM/GMAP/EXT: from EPRFI1 of ALADIN

!     Modifications.
!     --------------
!        Original : 96-08-12
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      INTEGER,INTENT(IN) :: KM
      REAL PFFT(NDGLSUR,NLEI2)
      REAL PSPVOR(:,:)  ,PSPDIV(:,:)
      REAL PSPHV (:,:,:),PSPSV (:,:,:)
      REAL PSPSP (:)
! === END OF INTERFACE BLOCK ===

      INTERFACE
#include "eprfi1bad.h"
#include "eprfi1b1ad.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       1.    EXTRACT FIELDS FROM SPECTRAL ARRAYS.
!              --------------------------------------------------

      IFIRST=1
      ILAST=NFLEVL

!*       1.1      VORTICITY AND DIVERGENCE.

      IVOR=1
      CALL EPRFI1BAD(KM,PFFT(1,IVOR),PSPVOR,IFIRST,ILAST)
      IDIV=2*NFLEVL+1
      CALL EPRFI1BAD(KM,PFFT(1,IDIV),PSPDIV,IFIRST,ILAST)

!*       1.2   SURFACE PRESSURE.

      IPS=8*NFLEVL+1
      CALL EPRFI1B1AD(KM,PFFT(1,IPS),PSPSP)

!*       1.3   PASSIV SCALAR VARIABLES.

      DO JV=1,NFPASS
        IPASS=2+8*NFLEVL+2*NFLEVL*(JV-1)+1
        CALL EPRFI1BAD(KM,PFFT(1,IPASS),PSPSV(:,:,JV),IFIRST,ILAST)
      ENDDO

!*       1.4   THERMO-DYNAMIC VARIABLES.

      DO JV=1,NFTHER
        ITHER=2+8*NFLEVL+2*NFLEVL*NFPASS+2*NFLEVL*(JV-1)+1
        CALL EPRFI1BAD(KM,PFFT(1,ITHER),PSPHV(:,:,JV),IFIRST,ILAST)
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EPRFI1AD
