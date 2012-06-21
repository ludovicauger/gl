SUBROUTINE EUPDSPB0AD(KM,KFIRST,KLAST,POA,PSPEC)
!ifdef DOC
!
!**** *EUPDSPB0* - Update spectral arrays after direct FFT transform
!
!     Purpose.
!     --------
!        To update spectral arrays for a fixed zonal wave-number
!         from values in POA.
!
!**   Interface.
!     ----------
!        CALL EUPDSPB(....)
!
!        Explicit arguments :  KM - zonal wavenumber
!        --------------------  KFLSUR - first dimension of PSPEC
!                              KFIRST - first field
!                              KLAST  - last field
!                              POA - work array
!                              PSPEC - spectral array
!
!        Implicit arguments :  None
!        --------------------
!
!     Method.
!     -------
!
!
!     Externals.
!     ----------
!
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!
!     Author.
!     -------
!        Patrick Le Moigne, CNRM/GMAP: from UPDSPB of Arpege/IFS
!
!     Modifications.
!     --------------
!        Original : 96-05-20
!     ------------------------------------------------------------------
!endif
!
#include "tsmbkind.h"

USE YEMDIM   , ONLY : NDGLSUR
!

IMPLICIT NONE
INTEGER_M,INTENT(IN)  :: KM,KFIRST,KLAST
REAL_B   ,INTENT(OUT) :: POA(NDGLSUR,2*(KLAST-KFIRST+1))
REAL_B   ,INTENT(IN)  :: PSPEC(:,:)
!
! === END OF INTERFACE BLOCK ===
!
END SUBROUTINE EUPDSPB0AD
