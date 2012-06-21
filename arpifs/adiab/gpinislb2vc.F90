SUBROUTINE GPINISLB2VC(KST,KEND,PSLB2VCVWEI)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMVC

#ifdef DOC
!**** *GPINISLB2VC - sets buffers to zero.

!     Purpose.
!     --------

!     Sets to zero the part of SLB2 buffers used only when 
!     thin layer hypothesis is relaxed. Used for semi-Lagrangian scheme only.

!**   Interface.
!     ----------
!        *CALL* *GPINISLB2VC(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KST          - first element of work in 'npromvc'-arrays.
!          KEND         - last element of work in 'npromvc'-arrays.

!        OUTPUT:
!          PSLB2VCVWEI  - SLB2-buffer for weight for vertical integrals.

!        Implicit arguments : see 'use yom...' above.
!        --------------------

!     Method.
!     -------
!        See documentation about semi-Lagrangian scheme.

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------

!     Author.
!     -------
!        K. YESSAD after routine GPINISLB.

!     Modifications.
!     --------------
!        Original : JUL 2001
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * DUMMY:
INTEGER_M,INTENT(IN) :: KST,KEND
REAL_B,INTENT(OUT)   :: PSLB2VCVWEI(NPROMVC,NFLEVG)

!     ------------------------------------------------------------------

!*      1. SET TO ZERO SLB2 BUFFERS.
!       ----------------------------

PSLB2VCVWEI(KST:KEND,1:NFLEVG)=_ZERO_

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPINISLB2VC
