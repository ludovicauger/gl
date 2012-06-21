SUBROUTINE TEST_VAR

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMVAR   , ONLY :     NSIM4D   ,RDX, NDIAG
USE YOMCVA   , ONLY : YVAZX     
USE YOMCT1   , ONLY : N1POS    ,N1GDI    ,N1SDI
USE YOMLUN   , ONLY : NULOUT
USE YOM_DISTRIBUTED_VECTORS

!     Purpose.
!     --------
!        Runs tests of variational subroutines.

!     Interface.
!     ----------
!        *CALL* *TEST_VAR

!     Externals.   GRTEST - test of gradient
!     ----------   

!     Reference.
!     ----------

!     Author.
!     -------
!        Y. Tremolet

!     Modifications.
!     --------------
!        Original : 00-06-16
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

IMPLICIT NONE

EXTERNAL SIM4D, PROSCA

!     LOCAL VARIABLES
LOGICAL :: LLTESTGR
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "grtest.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('TEST_VAR',0,ZHOOK_HANDLE)
WRITE(NULOUT,*)'BEGIN TESTVAR'

LLTESTGR=.TRUE.

!     ------------------------------------------------------------------

!        3.    Test of the gradient.
!              ---------------------

IF(LLTESTGR) THEN
  WRITE(NULOUT,*) '--- Testing the gradient ---'
  NDIAG=0
  N1POS=0
  N1SDI=0
  N1GDI=0
  NSIM4D=0
  CALL GRTEST(SIM4D,PROSCA,YVAZX,RDX,8,NULOUT)
  NSIM4D=1
  NDIAG=1
ENDIF

!     ------------------------------------------------------------------

WRITE(NULOUT,*)'END TESTVAR'

IF (LHOOK) CALL DR_HOOK('TEST_VAR',1,ZHOOK_HANDLE)
END SUBROUTINE TEST_VAR
