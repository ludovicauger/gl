SUBROUTINE EPRFI1B1(KM,PFFT,KSTART,KDIM,PSPEC)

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
!        *CALL* *EPRFI1B1(...)*

!        Explicit arguments :  KM     - zonal wavenumber
!        ------------------    PFFT   - spectral components for transform
!                              PSPEC  - spectral array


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
!        Patrick Le Moigne: CNRM/GMAP. from prfi1b of Arpege/IFS

!     Modifications.
!     --------------
!        Original : 96-05-20
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER_M,INTENT(IN) :: KDIM,KSTART,KM
REAL_B :: PFFT(KDIM,NDGLSUR)
REAL_B :: PSPEC(:)
! === END OF INTERFACE BLOCK ===

!     LOCAL INTEGER SCALARS
INTEGER_M :: II, INM, IR, JN


!     ------------------------------------------------------------------

!*       1.    EXTRACT FIELDS FROM SPECTRAL ARRAYS.
!              --------------------------------------------------


IR=1
II=IR+1
DO JN=1,NCPL2M(KM),2
  INM=NESM0(KM)+2*(JN-1)
  PFFT(KSTART-1+IR,JN) = PSPEC(INM  )
  PFFT(KSTART-1+IR,JN+1) = PSPEC(INM+1)
  PFFT(KSTART-1+II,JN) = PSPEC(INM+2)
  PFFT(KSTART-1+II,JN+1) = PSPEC(INM+3)
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EPRFI1B1
