SUBROUTINE SCAAS(KDUM,PX,PY,PSC)

!**** *SCAAS*  - SCALAR PRODUCT

!     Purpose.
!     --------
!           COMPUTES THE SCALAR PRODUCT OF TWO CONTROL VECTORS

!**   Interface.
!     ----------
!        *CALL* *SCAAS(PX,PY,PSC)

!        Explicit arguments :
!        --------------------
!        KDUM   : DIMENSION OF THE PROBLEM (not used)
!        PX     :
!        PY     :
!        PSC    : SCALAR PRODUCT OF PX AND PY

!        Implicit arguments : SCALP from YOMCVA
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        97-11-20 Mike Fisher : Distribute the work
!        02-08-09 Y Tremolet  : Moved out of module

#include "tsmbkind.h"

USE YOMCVA, ONLY : SCALP_DV
USE CONTROL_VECTORS

IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KDUM
TYPE(control_vector), INTENT(IN) :: PX,PY
REAL_B, INTENT(OUT) :: PSC

PSC = DOT_PRODUCT(PX,PY,SCALP_DV)

RETURN
END SUBROUTINE SCAAS
