SUBROUTINE GPINISLB2VC(KST,KEND,PSLB2VCVWEI)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NPROMVC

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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSLB2VCVWEI(NPROMVC,NFLEVG) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GPINISLB2VC',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*      1. SET TO ZERO SLB2 BUFFERS.
!       ----------------------------

PSLB2VCVWEI(KST:KEND,1:NFLEVG)=0.0_JPRB

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPINISLB2VC',1,ZHOOK_HANDLE)
END SUBROUTINE GPINISLB2VC
