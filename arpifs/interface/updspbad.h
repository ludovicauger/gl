SUBROUTINE UPDSPBAD(KM,KFIRST,KLAST,POA,PSPEC)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSMAX    ,NLED4
USE YOMLAP   , ONLY : NLTN     ,NASM0

#ifdef DOC

!**** *UPDSPBAD* - Update spectral arrays after direct Legendre transform

!     Purpose.
!     --------
!        To update a spectral array for a fixed zonal wave-number
!        from values in POA.

!**   Interface.
!     ----------
!        CALL UPDSPBAD(....)

!        Explicit arguments :  KM - zonal wavenumber
!        --------------------  KFLSUR - first dimension of PSPEC
!                              KFIELD - number of fields
!                              POA - work array
!                              PSPEC - spectral array

!        Implicit arguments :  The spectral arrays of the model.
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
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-02-02
!        D. Giard : 93-04-05 see UPDSPB
!        L. Isaksen : 95-01-10 Fill top of triangle with zeroes
!        L. Isaksen : 95-06-06 Reordering of spectral arrays
!        L. Isaksen : 96-02-20 Adapted for Message Passing
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER_M,INTENT(IN)    :: KM,KFIRST,KLAST
REAL_B   ,INTENT(OUT)   :: POA(NLED4,2*(KLAST-KFIRST+1))
REAL_B   ,INTENT(INOUT) :: PSPEC(:,:)
END SUBROUTINE UPDSPBAD
