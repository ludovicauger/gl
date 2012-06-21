SUBROUTINE TEST_VAR

#include "tsmbkind.h"

USE YOMVAR   , ONLY : NITER    ,NSIMU    ,NSIM4D   ,NUPTRA   ,RDX, NDIAG
USE YOMCVA   , ONLY : NVADIM   ,VAZX     ,VAZG
USE YOMCT0   , ONLY : NCONF    ,NSTOP    ,LGUESS   ,LOBS     ,&
            &LOBSREF ,LSIMOB   ,LOBSC1
USE YOMCT1   , ONLY : N1POS    ,N1GDI    ,N1SDI
USE YOMLUN   , ONLY : NULOUT
USE YOPHNC   , ONLY : LETRAJP
USE YOM_DISTRIBUTED_VECTORS
USE SUB_SCAAS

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
!     ------------------------------------------------------------------

IMPLICIT NONE

EXTERNAL SIM4D

!     LOCAL VARIABLES
LOGICAL :: LLTESTGR
LOGICAL :: LL1,LL2,LL3,LL4
REAL_B :: ZF

!     ------------------------------------------------------------------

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
  CALL GRTEST(SIM4D,SCAAS_DV_DV,NVADIM,VAZX,ZF,VAZG,RDX,8,NULOUT)
  NSIM4D=1
  NDIAG=1
ENDIF

!     ------------------------------------------------------------------

WRITE(NULOUT,*)'END TESTVAR'

RETURN
END SUBROUTINE TEST_VAR
