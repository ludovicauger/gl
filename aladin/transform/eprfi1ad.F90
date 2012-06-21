SUBROUTINE EPRFI1AD(KM,PFFT,PSPVOR,PSPDIV,PSPHV,PSPSV,PSPSP)

#include "tsmbkind.h"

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

IMPLICIT NONE

INTEGER_M,INTENT(IN) :: KM
REAL_B :: PFFT(NLEI2,NDGLSUR)
REAL_B :: PSPVOR(:,:)  ,PSPDIV(:,:)
REAL_B :: PSPHV (:,:,:),PSPSV (:,:,:)
REAL_B :: PSPSP (:)
! === END OF INTERFACE BLOCK ===

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDIV, IFIRST, ILAST, IPASS, IPS, ITHER, IVOR, JV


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
CALL EPRFI1BAD(KM,PFFT,IVOR,NLEI2,PSPVOR,IFIRST,ILAST)
IDIV=2*NFLEVL+1
CALL EPRFI1BAD(KM,PFFT,IDIV,NLEI2,PSPDIV,IFIRST,ILAST)

!*       1.2   SURFACE PRESSURE.

IPS=8*NFLEVL+1
CALL EPRFI1B1AD(KM,PFFT,IPS,NLEI2,PSPSP)

!*       1.3   PASSIV SCALAR VARIABLES.

DO JV=1,NFPASS
  IPASS=2+8*NFLEVL+2*NFLEVL*(JV-1)+1
  CALL EPRFI1BAD(KM,PFFT,IPASS,NLEI2,PSPSV(:,:,JV),IFIRST,ILAST)
ENDDO

!*       1.4   THERMO-DYNAMIC VARIABLES.

DO JV=1,NFTHER
  ITHER=2+8*NFLEVL+2*NFLEVL*NFPASS+2*NFLEVL*(JV-1)+1
  CALL EPRFI1BAD(KM,PFFT,ITHER,NLEI2,PSPHV(:,:,JV),IFIRST,ILAST)
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EPRFI1AD
