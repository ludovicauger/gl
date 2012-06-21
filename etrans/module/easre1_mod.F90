MODULE EASRE1_MOD
CONTAINS
SUBROUTINE EASRE1(KM,KMLOC,KF_OUT_LT,PIA)

#include "tsmbkind.h"

USE TPM_TRANS
 
USE EASRE1B_MOD


!**** *ASRE1* - Recombine antisymmetric and symmetric parts

!     Purpose.
!     --------
!        To recombine the antisymmetric and symmetric parts of the
!        Fourier arrays and update the correct parts of the state
!        variables.

!**   Interface.
!     ----------
!       *CALL* *ASRE1(...)

!        Explicit arguments : 
!        --------------------  
!                              KM - zonal wavenumber
!                              KMLOC - local zonal wavenumber
!                              PAOA1 - antisymmetric part of Fourier
!                              fields for zonal wavenumber KM (basic
!                              variables and N-S derivatives)
!                              PSOA1 - symmetric part of Fourier
!                              fields for zonal wavenumber KM (basic
!                              variables and N-S derivatives)

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.   ASRE1B - basic recombination routine
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 00-02-01 From ASRE1 in IFS CY22R1

!     ------------------------------------------------------------------


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M , INTENT(IN) :: KM
INTEGER_M , INTENT(IN) :: KMLOC
INTEGER_M , INTENT(IN) :: KF_OUT_LT

REAL_B    , INTENT(IN) :: PIA(:,:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IFLDS


!     ------------------------------------------------------------------

IFLDS = KF_OUT_LT

CALL EASRE1B(IFLDS,KM,KMLOC,PIA)

!     ------------------------------------------------------------------

END SUBROUTINE EASRE1
END MODULE EASRE1_MOD
