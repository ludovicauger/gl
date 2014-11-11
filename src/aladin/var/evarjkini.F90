SUBROUTINE EVARJKINI

!**** *EVARJKINI*  - reads in the inputs for Jk job , computes the
! the departure between the global analysis and the LAM background.

!     Purpose.
!     --------
!     variational assimilation

!**   Interface.
!     ----------
!        *CALL* *EVARJKINI

!        Implicit arguments :      The state variables of the model
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        Vincent Guidard & Claude Fischer  *CNRM/GMAP*

!     Modifications.
!     --------------
!        Original :     01-Apr-2004
!        B. Chapnik :   15-Jun-2008 recovered from some modification of
!                       unknown origin during cycle 30
!        B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NSPEC2
USE YOMDIMV  , ONLY : NFLEVL   ,NFLSUR
USE YOMSP    , ONLY : SPVOR,SPDIV,SPT,SPQ,SPSP
USE YOMMP    , ONLY : NBSETSP  ,NPSP
USE YOMMP0   , ONLY : MYSETB
USE YEMJK    , ONLY : SPJKINSP ,SPJKINVOR,SPJKINDIV,SPJKINT,SPJKINQ
USE YOM_YGFL , ONLY : YGFL     ,YQ

!     ------------------------------------------------------------------

IMPLICIT NONE

! arrays to read the global analysis file in LAM geometry
REAL(KIND=JPRB) :: ZCPOR(NSPEC2)       , ZCSP (NSPEC2)
REAL(KIND=JPRB) :: ZCVOR(NFLSUR,NSPEC2), ZCDIV(NFLSUR,NSPEC2)
REAL(KIND=JPRB) :: ZCT  (NFLSUR,NSPEC2)
REAL(KIND=JPRB) :: ZCSPD(NFLSUR,NSPEC2), ZCSVD(NFLSUR,NSPEC2)
REAL(KIND=JPRB) :: ZCNHX(NFLSUR,NSPEC2)
REAL(KIND=JPRB) :: ZCUB (NFLSUR), ZCVB(NFLSUR)
REAL(KIND=JPRB) :: ZCGFL(NFLSUR,NSPEC2,YGFL%NUMSPFLDS)
LOGICAL :: LLFIRST, LLINOR, LLSPOR, LLALLOC, LLDATA

INTEGER(KIND=JPIM) ::    J, JK, ILEN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "suspeca.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EVARJKINI',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

CALL FLUSH(NULOUT)

!*       0.    ALLOCATE memory for the innovations
!              -----------------------------------
LLALLOC = ALLOCATED(SPJKINVOR )
IF(.NOT.LLALLOC) THEN
  ILEN = NFLSUR*NSPEC2
  WRITE(NULOUT,*)'  EVARJKINI-  allocating SPJKINVOR. Length = ',ILEN
  ALLOCATE(SPJKINVOR(NFLSUR,NSPEC2))
ENDIF
SPJKINVOR = 0.0_JPRB

LLALLOC = ALLOCATED(SPJKINDIV )
IF(.NOT.LLALLOC) THEN
  ILEN = NFLSUR*NSPEC2
  WRITE(NULOUT,*)'  EVARJKINI-  allocating SPJKINDIV. Length = ',ILEN
  ALLOCATE(SPJKINDIV(NFLSUR,NSPEC2))
ENDIF
SPJKINDIV = 0.0_JPRB

LLALLOC = ALLOCATED(SPJKINT )
IF(.NOT.LLALLOC) THEN
  ILEN = NFLSUR*NSPEC2
  WRITE(NULOUT,*)'  EVARJKINI-  allocating SPJKINT. Length = ',ILEN
  ALLOCATE(SPJKINT(NFLSUR,NSPEC2))
ENDIF
SPJKINT = 0.0_JPRB

LLALLOC = ALLOCATED(SPJKINQ )
IF(.NOT.LLALLOC) THEN
  ILEN = NFLSUR*NSPEC2
  WRITE(NULOUT,*)'  EVARJKINI-  allocating SPJKINQ. Length = ',ILEN
  ALLOCATE(SPJKINQ(NFLSUR,NSPEC2))
ENDIF
SPJKINQ = 0.0_JPRB

LLALLOC = ALLOCATED(SPJKINSP )
IF(.NOT.LLALLOC) THEN
  ILEN = NSPEC2
  WRITE(NULOUT,*)'  EVARJKINI-  allocating SPJKINSP. Length = ',ILEN
  ALLOCATE(SPJKINSP(NSPEC2))
ENDIF
SPJKINSP = 0.0_JPRB

CALL FLUSH(NULOUT)

!     ------------------------------------------------------------------

!*       1.    READ the correction file
!              ------------------------

LLFIRST=.TRUE.
LLSPOR=.FALSE.
LLINOR=.FALSE.

CALL SUSPECA(-11,LLDATA,&
 & ZCVOR,ZCDIV,ZCT,ZCGFL,ZCSP,ZCPOR,ZCSPD,ZCSVD,ZCNHX,ZCUB,ZCVB,LDINOR=LLINOR)

IF (LLDATA) write(nulout,*) 'SUSPECA  LLDATA VRAI'
!     ------------------------------------------------------------------

!*       2.    EVALUATE  difference lam background - global analysis
!              -----------------------------------------------------

IF(NPSP == 1) THEN
  IF (MYSETB  ==  NBSETSP) THEN
! result = xb - xAA
    DO J=1,NSPEC2
      SPJKINSP(J)= SPSP(J) - ZCSP(J)
    ENDDO
  ENDIF
ENDIF

DO J=1,NSPEC2
  DO JK=1,NFLEVL
    SPJKINVOR(JK,J) = SPVOR(JK,J) - ZCVOR(JK,J)
    SPJKINDIV(JK,J) = SPDIV(JK,J) - ZCDIV(JK,J)
    SPJKINT  (JK,J) = SPT(JK,J) - ZCT  (JK,J)
    IF (YQ%LSP) THEN
      SPJKINQ(JK,J) = SPQ(JK,J) - ZCGFL(JK,J,YQ%MPSP)
    ENDIF
  ENDDO
ENDDO

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EVARJKINI',1,ZHOOK_HANDLE)
END SUBROUTINE EVARJKINI
