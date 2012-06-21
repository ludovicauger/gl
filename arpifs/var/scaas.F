      SUBROUTINE SCAAS(KDPROB,PX,PY,PSC)

!**** *SCAAS*  - SCALAR PRODUCT

!     Purpose.
!     --------
!           COMPUTES THE SCALAR PRODUCT OF TWO VECTORS

!**   Interface.
!     ----------
!        *CALL* *SCAAS(KDPROB,PX,PY,PSC)

!        Explicit arguments :
!        --------------------
!        KDPROB : DIMENSION OF THE PROBLEM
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
!      -----------------------------------------------------------------


      USE YOMCVA   , ONLY : SCALP

      IMPLICIT LOGICAL(L)

      REAL PX(KDPROB),PY(KDPROB)
!      -----------------------------------------------------------------

!*       1.    COMPUTES SCALAR PRODUCT.
!              ------------------------

      PSC=SUM(PX(:)*PY(:)*SCALP(:))

!      -----------------------------------------------------------------

      RETURN
      END SUBROUTINE SCAAS
