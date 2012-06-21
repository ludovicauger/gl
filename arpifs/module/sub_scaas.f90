      MODULE SUB_SCAAS

!**** *SCAAS*  - SCALAR PRODUCT

!     Purpose.
!     --------
!           COMPUTES THE SCALAR PRODUCT OF TWO DISTRIBUTED VECTORS OR ARRAYS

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
!        97-11-20 Mike Fisher : Distribute the work

      USE YOMCVA   , ONLY : SCALP,   SCALP_DV, WORK_CVS
      USE YOM_DISTRIBUTED_VECTORS

      IMPLICIT NONE
      PRIVATE
      PUBLIC SCAAS,SCAAS_DV_DV

      INTERFACE SCAAS
        MODULE PROCEDURE SCAAS_AR_AR,SCAAS_DV_DV
      END INTERFACE

      CONTAINS

      SUBROUTINE SCAAS_DV_DV(KDPROB,PX,PY,PSC)
      INTEGER, INTENT(IN)  :: KDPROB
      TYPE (DISTRIBUTED_VECTOR),    INTENT(IN)  :: PX,PY
      REAL,INTENT(OUT) :: PSC
!      -----------------------------------------------------------------

!*       1.    COMPUTES SCALAR PRODUCT.
!              ------------------------

      WORK_CVS%local(:) = PY%local(:)*SCALP_DV%local(:)

      PSC = DOT_PRODUCT (PX,WORK_CVS)

!      -----------------------------------------------------------------

      RETURN
      END SUBROUTINE SCAAS_DV_DV

      SUBROUTINE SCAAS_AR_AR(KDPROB,PX,PY,PSC)
      INTEGER, INTENT(IN)  :: KDPROB
      REAL,    INTENT(IN)  :: PX(KDPROB),PY(KDPROB)
      REAL,    INTENT(OUT) :: PSC
!      -----------------------------------------------------------------

!*       1.    COMPUTES SCALAR PRODUCT.
!              ------------------------
      WORK_CVS%local(:) = PY(WORK_CVS%local_start:WORK_CVS%local_end)
     &              *SCALP_DV%local(:)

      PSC = DOT_PRODUCT (PX,WORK_CVS)

      RETURN
      END SUBROUTINE SCAAS_AR_AR

      END MODULE SUB_SCAAS

