SUBROUTINE EUPDSPB1AD(KM,POA,PSPEC)

#include "tsmbkind.h"

USE YEMDIM   , ONLY : NDGLSUR
USE YEMLAP   , ONLY : NCPL2M   ,NESM0

#ifdef DOC

!**** *EUPDSPB1* - Update spectral arrays after direct meridional FFT

!     Purpose.
!     --------
!        To update spectral arrays for a fixed zonal wave-number
!         from values in POA.

!**   Interface.
!     ----------
!        CALL EUPDSPB(....)

!        Explicit arguments :  KM - zonal wavenumber
!        --------------------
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
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Patrick Le Moigne, CNRM/GMAP: from UPDSPB1 of Arpege/IFS

!     Modifications.
!     --------------
!        Original : 96-05-20
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER_M,INTENT(IN)    :: KM
REAL_B   ,INTENT(OUT)   :: POA(NDGLSUR,2)
REAL_B   ,INTENT(IN)    :: PSPEC(:)
END SUBROUTINE EUPDSPB1AD
