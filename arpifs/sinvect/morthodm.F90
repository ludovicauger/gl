SUBROUTINE MORTHODM ( YD_V, YD_AV, YD_BV, P_HES1, K_MITER, K_ITS )

!**** *MORTHODM*   - Routine to orthogonalize a vector 

!     Purpose.
!     --------
!        Orthonormalize a vector v(.,its) with respect to the B 
!        inner product and then determine Av(1,its) and Bv(.,its). 
!        The B operator is the symmetric positive operator in Ax=cBx
!**   Interface.
!     ----------
!        *CALL* *MORTHO( V, AV, BV, HES1, MITER, ITS )

!        Explicit arguments :
!        --------------------
!        input  : v,av,bv,hes1,its
!        output : hes1,av,bv

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        See documentation

!     Author.
!     -------
!        Martin van Gijzen *Utrecht University*

!     Modifications.
!     --------------
!        Original : 95-10-5
!        Mike Fisher 97-10-05 : Distributed memory version
!        Y.Tremolet  02-08-08 : Use control_vectors.
!**********************************************************************
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE CONTROL_VECTORS

IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(IN)    :: K_MITER 
TYPE(CONTROL_VECTOR)               :: YD_V(K_MITER) ! UNDETERMINED INTENT
TYPE(CONTROL_VECTOR)               :: YD_AV(K_MITER) ! UNDETERMINED INTENT
TYPE(CONTROL_VECTOR)               :: YD_BV(K_MITER) ! UNDETERMINED INTENT
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P_HES1(K_MITER,K_MITER) 
INTEGER(KIND=JPIM),INTENT(IN)    :: K_ITS 
!...     BLAS:
REAL(KIND=JPRB) ::             Z_T
INTEGER(KIND=JPIM) ::          J
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "opk.intfb.h"
#include "opm.intfb.h"

!...     Orthogonalize the new basis vector:

IF (LHOOK) CALL DR_HOOK('MORTHODM',0,ZHOOK_HANDLE)
DO J = 1, K_ITS-1
  Z_T = DOT_PRODUCT(YD_BV(J),YD_V(K_ITS))
  YD_V(K_ITS)%data = YD_V(K_ITS)%data - Z_T*YD_V(J)%data
ENDDO

!...     Normalize in B-norm:
CALL OPM( YD_V(K_ITS), YD_BV(K_ITS) )
Z_T = DOT_PRODUCT(YD_BV(K_ITS),YD_V(K_ITS))

IF ( Z_T  <=  0.0_JPRB ) THEN
  WRITE(0,*) ' DEPENDENT BASIS-VECTORS '
  CALL ABOR1(' DEPENDENT BASIS-VECTORS ')
ELSEIF ( Z_T  <=  1.D-12 ) THEN
  WRITE(0,*) ' NEARLY DEPENDENT BASIS-VECTORS '
  Z_T = 1.0_JPRB/SQRT( Z_T )
  YD_V(K_ITS)%data = Z_T*YD_V(K_ITS)%data
  DO J = 1, K_ITS-1
    Z_T = DOT_PRODUCT(YD_BV(J),YD_V(K_ITS))
    YD_V(K_ITS)%data = YD_V(K_ITS)%data - Z_T*YD_V(J)%data
  ENDDO
  CALL OPM( YD_V(K_ITS), YD_BV(K_ITS) )
  Z_T = DOT_PRODUCT(YD_BV(K_ITS),YD_V(K_ITS))
ENDIF
IF ( Z_T  <=  0.0_JPRB ) THEN
  WRITE(0,*) ' DEPENDENT BASIS-VECTORS '
  CALL ABOR1(' DEPENDENT BASIS-VECTORS 2')
ENDIF
Z_T = 1.0_JPRB/SQRT( Z_T )
YD_V (K_ITS)%data = Z_T*YD_V (K_ITS)%data
YD_BV(K_ITS)%data = Z_T*YD_BV(K_ITS)%data

!...     Compute Av

CALL OPK( YD_V(K_ITS), YD_AV(K_ITS) )

!...     Compute next row and column of projected matrix
DO J = 1, K_ITS
  P_HES1(J,K_ITS) = DOT_PRODUCT(YD_V(J),YD_AV(K_ITS))
ENDDO

IF (LHOOK) CALL DR_HOOK('MORTHODM',1,ZHOOK_HANDLE)
END SUBROUTINE MORTHODM
