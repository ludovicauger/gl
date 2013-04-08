MODULE JB_CONTROL_VECTORS_MOD

!   Purpose.
!   --------
!     Define CONTROL_VECTOR type and related operations.
!
!   Author.
!   -------
!     M. Fisher
!
!   Modifications.
!   -------------- 
!     Original   09-08-12  Split from CONTROL_VECTORS
! ------------------------------------------------------------------

USE JB_CONTROL_VECTORS_BASE_MOD, ONLY: JB_CONTROL_VECTOR, &
     & ALLOCATE_JB_CTLVEC, DEALLOCATE_JB_CTLVEC, &
     & ALLOCATE_JB_CTLVEC_NODATA, DEALLOCATE_JB_CTLVEC_NODATA

USE JB_CONTROL_VECTORS_OPER_MOD, ONLY: ASSIGNMENT(=), INVERSE

USE JB_CONTROL_VECTORS_PARA_MOD, ONLY: DOT_PRODUCT, MAXVAL, MINVAL, SUM, &
     & JB_CTLVEC_SQNORM, JB_CTLVEC_NORM

IMPLICIT NONE
PRIVATE
PUBLIC JB_CONTROL_VECTOR, ALLOCATE_JB_CTLVEC, DEALLOCATE_JB_CTLVEC, &
     & ASSIGNMENT(=), INVERSE, DOT_PRODUCT, MAXVAL, MINVAL, SUM, &
     & JB_CTLVEC_SQNORM, JB_CTLVEC_NORM

! ------------------------------------------------------------------

END MODULE JB_CONTROL_VECTORS_MOD
