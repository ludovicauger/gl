SUBROUTINE GPINISLB2X0L(KST,KEND,&
 &PSLB2XU0L,PSLB2XV0L,PSLB2XT0L,PSLB2XQ0L,PSLB2XO30L,&
 &PSLB2XL0L,PSLB2XI0L,PSLB2XSV0L,PSLB2XSPD0L,PSLB2XSVD0L,&
 &PSLB2XSP0L)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NFPASS   ,NPROMA   ,NPROMNH  ,&
            &LSPQ     ,LSPO3    ,LSPL     ,LSPI
USE YOMDYN   , ONLY : LADVAMV
USE YOMCT0   , ONLY : LNHDYN

#ifdef DOC
!**** *GPINISLB2X0L - sets buffers to zero.

!     Purpose.
!     --------

!     Sets to zero the buffers containing horizontal derivatives for
!     option 'lradvtoro' used in the semi-Lagrangian scheme.

!**   Interface.
!     ----------
!        *CALL* *GPINISLB2X0L(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KST          - first element of work in 'nproma'-arrays.
!          KEND         - last element of work in 'nproma'-arrays.

!        OUTPUT:
!          PSLB2XU0L    - SLB2-buffer for first derivative of U-wind.
!          PSLB2XV0L    - SLB2-buffer for first derivative of V-wind. 
!          PSLB2XT0L    - SLB2-buffer for first derivative of T.
!          PSLB2XQ0L    - SLB2-buffer for first derivative of q.
!          PSLB2XO30L   - SLB2-buffer for first derivative of O3.
!          PSLB2XL0L    - SLB2-buffer for first derivative of liquid water.
!          PSLB2XI0L    - SLB2-buffer for first derivative of ice.
!          PSLB2XSV0L   - SLB2-buffer for first derivative of passive scalars.
!          PSLB2XSPD0L  - SLB2-buffer for first derivative of Pcha.
!          PSLB2XSVD0L  - SLB2-buffer for first derivative of dcha.
!          PSLB2XSP0L   - SLB2-buffer for first derivative of ps/ln(ps).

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
!        Original : DEC 1998
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


! * DUMMY:
INTEGER_M,INTENT(IN) :: KST,KEND
REAL_B,INTENT(OUT) :: PSLB2XU0L(NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PSLB2XV0L(NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PSLB2XT0L(NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PSLB2XQ0L(NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PSLB2XO30L(NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PSLB2XL0L(NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PSLB2XI0L(NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PSLB2XSV0L(NPROMA,NFLEVG,NFPASS)
REAL_B,INTENT(OUT) :: PSLB2XSPD0L(NPROMNH,NFLEVG)
REAL_B,INTENT(OUT) :: PSLB2XSVD0L(NPROMNH,NFLEVG)
REAL_B,INTENT(OUT) :: PSLB2XSP0L(NPROMA)

!     ------------------------------------------------------------------

!*      1. SET TO ZERO SLB2 BUFFERS FOR DERIVATIVES.
!       --------------------------------------------

PSLB2XU0L(KST:KEND,1:NFLEVG)=_ZERO_
PSLB2XV0L(KST:KEND,1:NFLEVG)=_ZERO_
PSLB2XT0L(KST:KEND,1:NFLEVG)=_ZERO_
IF (LSPQ) PSLB2XQ0L(KST:KEND,1:NFLEVG)=_ZERO_
IF (LSPO3) PSLB2XO30L(KST:KEND,1:NFLEVG)=_ZERO_
IF (LADVAMV.AND.LSPL) PSLB2XL0L(KST:KEND,1:NFLEVG)=_ZERO_
IF (LADVAMV.AND.LSPI) PSLB2XI0L(KST:KEND,1:NFLEVG)=_ZERO_
PSLB2XSV0L(KST:KEND,1:NFLEVG,1:NFPASS)=_ZERO_
IF (LNHDYN) PSLB2XSPD0L(KST:KEND,1:NFLEVG)=_ZERO_
IF (LNHDYN) PSLB2XSVD0L(KST:KEND,1:NFLEVG)=_ZERO_
PSLB2XSP0L(KST:KEND)=_ZERO_

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPINISLB2X0L
