SUBROUTINE EUPDSPBAD(KM,KFIRST,KLAST,POA,KSTART,KDIM,PSPEC)

#include "tsmbkind.h"

USE YEMDIM   , ONLY : NDGLSUR
USE YEMLAP   , ONLY : NCPL2M   ,NESM0

#ifdef DOC

!**** *EUPDSPBAD* - Update spectral arrays after direct meridional FFT--adjoint

!     Purpose.
!     --------
!        To update spectral arrays for a fixed zonal wave-number
!         from values in POA.

!**   Interface.
!     ----------
!        CALL EUPDSPBAD(KM,KFIRST,KLAST,POA,PSPEC)

!        Explicit arguments :
!        --------------------  KM - zonal wavenumber
!                              KFIRST - first field
!                              KLAST  - last field
!                              POA - work array
!                              PSPEC - spectral array

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation on TL and AD

!     Author.
!     -------
!        Andras Horanyi, CNRM/GMAP/EXT: from EUPDSPB of ALADIN

!     Modifications.
!     --------------
!        Original : 96-08-12
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER_M,INTENT(IN)  :: KSTART,KDIM,KM,KFIRST,KLAST
REAL_B   ,INTENT(IN)  :: PSPEC(:,:)
REAL_B   ,INTENT(OUT) :: POA(KDIM,NDGLSUR)
END SUBROUTINE EUPDSPBAD
