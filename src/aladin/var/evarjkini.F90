SUBROUTINE EVARJKINI(YDGEOMETRY,YDGFL,YDGFL5,YDDYN,YDML_GCONF,YDML_LBC,YDSP)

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
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE MODEL_GENERAL_CONF_MOD , ONLY : MODEL_GENERAL_CONF_TYPE
USE YOMDYN       , ONLY : TDYN
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGFL   , ONLY : TGFL
USE YEMLBC_MODEL, ONLY : TELBC_MODEL
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMMP0   , ONLY : MYSETB
USE YEMJK    , ONLY : SPJKINSP ,SPJKINVOR,SPJKINDIV,SPJKINT,SPJKINQ
USE SPECTRAL_FIELDS_DATA, ONLY: SPECTRAL_FIELD

!     ------------------------------------------------------------------

IMPLICIT NONE

! arrays to read the global analysis file in LAM geometry
TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TGFL), INTENT(INOUT) :: YDGFL
TYPE(TGFL), INTENT(INOUT) :: YDGFL5
TYPE(TDYN)     ,INTENT(INOUT) :: YDDYN
TYPE(MODEL_GENERAL_CONF_TYPE),INTENT(INOUT):: YDML_GCONF
TYPE(TELBC_MODEL), INTENT(INOUT) :: YDML_LBC
TYPE(SPECTRAL_FIELD), INTENT(INOUT)  :: YDSP
REAL(KIND=JPRB) :: ZCPOR(YDGEOMETRY%YRDIM%NSPEC2)       , ZCSP (YDGEOMETRY%YRDIM%NSPEC2)
REAL(KIND=JPRB) :: ZCVOR(YDGEOMETRY%YRDIMV%NFLSUR,YDGEOMETRY%YRDIM%NSPEC2),&
 &  ZCDIV(YDGEOMETRY%YRDIMV%NFLSUR,YDGEOMETRY%YRDIM%NSPEC2)
REAL(KIND=JPRB) :: ZCT  (YDGEOMETRY%YRDIMV%NFLSUR,YDGEOMETRY%YRDIM%NSPEC2)
REAL(KIND=JPRB) :: ZCSPD(YDGEOMETRY%YRDIMV%NFLSUR,YDGEOMETRY%YRDIM%NSPEC2),&
 &  ZCSVD(YDGEOMETRY%YRDIMV%NFLSUR,YDGEOMETRY%YRDIM%NSPEC2)
REAL(KIND=JPRB) :: ZCUB (YDGEOMETRY%YRDIMV%NFLSUR), ZCVB(YDGEOMETRY%YRDIMV%NFLSUR)
REAL(KIND=JPRB) :: ZCGFL(YDGEOMETRY%YRDIMV%NFLSUR,YDGEOMETRY%YRDIM%NSPEC2,YDML_GCONF%YGFL%NUMSPFLDS)
LOGICAL :: LLFIRST, LLINOR, LLSPOR, LLALLOC, LLDATA

INTEGER(KIND=JPIM) ::    J, JK, ILEN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "suspeca.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EVARJKINI',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM, &
  & YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, YGFL=>YDML_GCONF%YGFL)
ASSOCIATE( &
 & NFLEVL=>YDDIMV%NFLEVL, NFLSUR=>YDDIMV%NFLSUR, &
 & NSPEC2=>YDDIM%NSPEC2, &
 & NUMSPFLDS=>YGFL%NUMSPFLDS, &
 & NPSP=>YDMP%NPSP, NBSETSP=>YDMP%NBSETSP)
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

CALL SUSPECA(YDGEOMETRY,YDGFL,YDML_GCONF,YDDYN,YDML_LBC,YDSP,-11,LLDATA,LDINOR=LLINOR)

IF (LLDATA) WRITE(NULOUT,*) 'SUSPECA  LLDATA VRAI'
!     ------------------------------------------------------------------

!*       2.    EVALUATE  difference lam background - global analysis
!              -----------------------------------------------------

IF(NPSP == 1) THEN
  IF (MYSETB  ==  NBSETSP) THEN
! result = xb - xAA
    DO J=1,NSPEC2
      SPJKINSP(J)= YDSP%SP(J) - ZCSP(J)
    ENDDO
  ENDIF
ENDIF

DO J=1,NSPEC2
  DO JK=1,NFLEVL
    SPJKINVOR(JK,J) = YDSP%VOR(JK,J) - ZCVOR(JK,J)
    SPJKINDIV(JK,J) = YDSP%DIV(JK,J) - ZCDIV(JK,J)
    SPJKINT  (JK,J) = YDSP%T(JK,J) - ZCT  (JK,J)
    IF (YGFL%YQ%LSP) THEN
      SPJKINQ(JK,J) = YDSP%Q(JK,J) - ZCGFL(JK,J,YGFL%YQ%MPSP)
    ENDIF
  ENDDO
ENDDO

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('EVARJKINI',1,ZHOOK_HANDLE)
END SUBROUTINE EVARJKINI
