SUBROUTINE EUPDSPB0(KM,KFIRST,KLAST,POA,PSPEC)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSPEC2G
USE YEMDIM   , ONLY : NDGLSUR
USE YEMLAP   , ONLY : NCPL2M   ,NESM0G

#ifdef DOC

!**** *EUPDSPB0* - Update spectral arrays after direct FFT transform

!     Purpose.
!     --------
!        To update spectral arrays for a fixed zonal wave-number
!         from values in POA.

!**   Interface.
!     ----------
!        CALL EUPDSPB(....)

!        Explicit arguments :  KM - zonal wavenumber
!        --------------------  KFLSUR - first dimension of PSPEC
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
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Patrick Le Moigne, CNRM/GMAP: from UPDSPB of Arpege/IFS

!     Modifications.
!     --------------
!        Original : 96-05-20
!        Modified : 98-11-21 R. El Khatib Replace NCPL2MG by NCPL2M
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER_M,INTENT(IN)  :: KM,KFIRST,KLAST
REAL_B   ,INTENT(IN)  :: POA(2*(KLAST-KFIRST+1),NDGLSUR)
REAL_B   ,INTENT(OUT) :: PSPEC(KLAST-KFIRST+1,NSPEC2G)
END SUBROUTINE EUPDSPB0
