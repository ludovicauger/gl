      SUBROUTINE EPRFI1(KM,PFFT,PSPVOR,PSPDIV,PSPHV,PSPSV,PSPSP,
     &                  PSPEVELT)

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
      IMPLICIT LOGICAL (L)
      INTEGER,INTENT(IN) :: KM
      REAL PFFT(NDGLSUR,NLEI2)
      REAL PSPVOR(:,:)  ,PSPDIV(:,:)
      REAL PSPHV (:,:,:),PSPSV (:,:,:)
      REAL PSPSP (:)    ,PSPEVELT(:)
! === END OF INTERFACE BLOCK ===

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
      CALL EPRFI1B(KM,PFFT(1,IVOR),PSPVOR,IFIRST,ILAST)
      IDIV=2*NFLEVL+1
      CALL EPRFI1B(KM,PFFT(1,IDIV),PSPDIV,IFIRST,ILAST)

!*       1.2   SURFACE PRESSURE.

      IPS=8*NFLEVL+1
      CALL EPRFI1B1(KM,PFFT(1,IPS),PSPSP)

!*       1.3   PASSIV SCALAR VARIABLES.

      DO JV=1,NFPASS
        IPASS=2+8*NFLEVL+2*NFLEVL*(JV-1)+1
        CALL EPRFI1B(KM,PFFT(1,IPASS),PSPSV(:,:,JV),IFIRST,ILAST)
      ENDDO

!*       1.4   THERMO-DYNAMIC VARIABLES.

      DO JV=1,NFTHER
        ITHER=2+8*NFLEVL+2*NFLEVL*NFPASS+2*NFLEVL*(JV-1)+1
        CALL EPRFI1B(KM,PFFT(1,ITHER),PSPHV(:,:,JV),IFIRST,ILAST)
      ENDDO

!*       1.5   ETA DOT_TOP.                

      IF(LRUBC) THEN
        IEVT=NFLEVL*(8+4*NFPASS+4*NFTHER)+4 +1              
        CALL EPRFI1B1(KM,PFFT(1,IEVT),PSPEVELT)
      ENDIF    

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EPRFI1
