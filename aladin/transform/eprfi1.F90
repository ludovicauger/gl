SUBROUTINE EPRFI1(KM,PFFT,PSPVOR,PSPDIV,PSPHV,PSPSV,PSPSP,PSPEVELT)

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
REAL_B :: PFFT(NLEI2,NDGLSUR)
REAL_B :: PSPVOR(:,:)  ,PSPDIV(:,:)
REAL_B :: PSPHV (:,:,:),PSPSV (:,:,:)
REAL_B :: PSPSP (:)    ,PSPEVELT(:)
! === END OF INTERFACE BLOCK ===

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDIV, IEVT, IFIRST, ILAST, IPASS, IPS, ITHER, IVOR, JV


INTERFACE
#include "eprfi1b.h"
#include "eprfi1b1.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       1.    EXTRACT FIELDS FROM SPECTRAL ARRAYS.
!              --------------------------------------------------

IFIRST=1
ILAST=NFLEVL

!*       1.1      VORTICITY AND DIVERGENCE.

IVOR=1
CALL EPRFI1B(KM,PFFT,IVOR,NLEI2,PSPVOR,IFIRST,ILAST)
IDIV=2*NFLEVL+1
CALL EPRFI1B(KM,PFFT,IDIV,NLEI2,PSPDIV,IFIRST,ILAST)

!*       1.2   SURFACE PRESSURE.

IPS=8*NFLEVL+1
CALL EPRFI1B1(KM,PFFT,IPS,NLEI2,PSPSP)

!*       1.3   PASSIV SCALAR VARIABLES.

DO JV=1,NFPASS
  IPASS=2+8*NFLEVL+2*NFLEVL*(JV-1)+1
  CALL EPRFI1B(KM,PFFT,IPASS,NLEI2,PSPSV(:,:,JV),IFIRST,ILAST)
ENDDO

!*       1.4   THERMO-DYNAMIC VARIABLES.

DO JV=1,NFTHER
  ITHER=2+8*NFLEVL+2*NFLEVL*NFPASS+2*NFLEVL*(JV-1)+1
  CALL EPRFI1B(KM,PFFT,ITHER,NLEI2,PSPHV(:,:,JV),IFIRST,ILAST)
ENDDO

!*       1.5   ETA DOT_TOP.

IF(LRUBC) THEN
  IEVT=NFLEVL*(8+4*NFPASS+4*NFTHER)+4 +1
  CALL EPRFI1B1(KM,PFFT,IEVT,NLEI2,PSPEVELT)
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EPRFI1
