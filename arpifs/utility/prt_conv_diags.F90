SUBROUTINE PRT_CONV_DIAGS(YDGEOMETRY)

!     Purpose.
!     --------
!        Print convergence diagnostics.

!     Author.
!     -------
!        Y.Tremolet

!     Modifications.
!     --------------
!        Original : 03-Nov-2004
!        M.Fisher : 15-Feb-2013 CVA_STRUCT
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
! ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMLUN  , ONLY: NULOUT
USE YOMCVA  , ONLY: CVA_STRUCT
USE YOMVCGL , ONLY: NVCGLEV, YVCGLEV, RCGLEV, NVCGLPC, YVCGLPC

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)   :: YDGEOMETRY
INTEGER(KIND=JPIM) :: JJ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "prt_ctlvec_norms.intfb.h"
#include "prt_ctlvec_max.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('PRT_CONV_DIAGS',0,ZHOOK_HANDLE)

! Control vector
! --------------
WRITE(NULOUT,*)'PRT_CONV_DIAGS: Control Vector'
CALL PRT_CTLVEC_NORMS(YDGEOMETRY,CVA_STRUCT%YVAZX,'VAZX')

! Preconditioning vectors
! -----------------------
WRITE(NULOUT,*)'PRT_CONV_DIAGS: Preconditioning vectors NVCGLPC=',NVCGLPC
DO JJ=1,NVCGLPC
  WRITE(NULOUT,*)'Preconditioning vector',JJ
  CALL PRT_CTLVEC_MAX(YDGEOMETRY,YVCGLPC(JJ),'PC')
ENDDO

! Eigenvectors
! ------------
WRITE(NULOUT,*)'PRT_CONV_DIAGS: Converged eigenvectors NVCGLEV=',NVCGLEV
DO JJ=1,NVCGLEV
  WRITE(NULOUT,*)'Eigenvector',JJ,'Eigenvalue=',RCGLEV(JJ)
  CALL PRT_CTLVEC_MAX(YDGEOMETRY,YVCGLEV(JJ),'EV')
ENDDO

IF (LHOOK) CALL DR_HOOK('PRT_CONV_DIAGS',1,ZHOOK_HANDLE)
END SUBROUTINE PRT_CONV_DIAGS
