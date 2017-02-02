SUBROUTINE SUPERT(YDGEOMETRY,YD_PERTURB,YD_SCALP_STRUCT,PVAL)

!**** *SUPERT*  - INITIALIZATION OF A PERTURBATION

!     Purpose.
!     --------
!           INITIALIZATION OF A PERTURBATION

!**   Interface.
!     ----------
!        *CALL* *SUPERT(...)

!        Explicit arguments :
!        --------------------
!        YD_PERTURB : ARRAY WHICH CONTAIN THE PERTURBATION
!        PVAL       : REAL VALUE

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*   87-10-15

!     Modifications.
!     --------------
!      M.Fisher     02-09-30 : RANDOM_NUMBERS_MIX
!      Y.Tremolet   02-11-12 : Use control_vectors.
!      C.Soci       03-05-23 : Provisional switch off of setimzero for LAM
!                              (zeros produce corrupted TL tests in e501)
!      Y.Tremolet   03-08-04 : Avoid generating the same vector at each call.
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Fisher     15-Feb-2013 SCALP_STRUCT and CVA_DATA
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LELAM
USE YOMCVA   , ONLY : CVA_DATA,   SCALP_STRUCT_TYPE
USE CONTROL_VECTORS
USE RANDOM_NUMBERS_MIX

IMPLICIT NONE

TYPE(GEOMETRY)      ,INTENT(IN)    :: YDGEOMETRY
TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YD_PERTURB 
TYPE(SCALP_STRUCT_TYPE),INTENT(INOUT) :: YD_SCALP_STRUCT
REAL(KIND=JPRB)     ,INTENT(IN)    :: PVAL 

REAL(KIND=JPRB), ALLOCATABLE :: ZRAND(:)
REAL(KIND=JPRB) :: ZRAND2(YDGEOMETRY%YRDIM%NSPEC2G), ZRAND3(YDGEOMETRY%YRDIM%NSPEC2G*YDGEOMETRY%YRDIMV%NFLEVG)
INTEGER(KIND=JPIM) :: II,JJ,JF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

LOGICAL, SAVE :: LLINIT=.TRUE.
TYPE(RANDOMNUMBERSTREAM), SAVE :: YL_RANDOM_STREAM

#include "setimzero.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUPERT',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM, &
  & YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, YDLAP=>YDGEOMETRY%YRLAP)
ASSOCIATE(NSPEC2G=>YDDIM%NSPEC2G, &
 & NFLEVG=>YDDIMV%NFLEVG)

!--- First call only, initialize private random number stream

IF (LLINIT) THEN
  CALL INITIALIZE_RANDOM_NUMBERS(1,YL_RANDOM_STREAM)
  LLINIT=.FALSE.
ENDIF

! This part is duplicated on all PEs.

ALLOCATE(ZRAND(YD_PERTURB%NSIZEG))
CALL UNIFORM_DISTRIBUTION(ZRAND2,YL_RANDOM_STREAM)

! 2D fields first
II=0
DO JF=1,CVA_DATA%NVA2D
  DO JJ=1,NSPEC2G
    II=II+1
    ZRAND(II)=ZRAND2(JJ)
  ENDDO
ENDDO

! Then 3D fields
CALL UNIFORM_DISTRIBUTION(ZRAND3,YL_RANDOM_STREAM)
DO JF=1,CVA_DATA%NVA3D
  DO JJ=1,NSPEC2G*NFLEVG
    II=II+1
    ZRAND(II)=ZRAND3(JJ)
  ENDDO
ENDDO

! Remaining part is done at once.
IF(II < YD_PERTURB%NSIZEG)THEN
  CALL UNIFORM_DISTRIBUTION(ZRAND(II+1:YD_PERTURB%NSIZEG),YL_RANDOM_STREAM)
ENDIF
YD_PERTURB=ZRAND
DEALLOCATE(ZRAND)

write(0,*) 'in supert, going to use SCALP_STRUCT%YRSCALPSQRT%DATA :', & 
 & sum( YD_SCALP_STRUCT%YRSCALPSQRT%DATA*YD_SCALP_STRUCT%YRSCALPSQRT%DATA)
! Back to distributed computations.
YD_PERTURB%DATA(:) = PVAL * (1.0_JPRB-2.0_JPRB*YD_PERTURB%DATA(:))
YD_PERTURB%DATA(:) = YD_PERTURB%DATA(:) * YD_SCALP_STRUCT%YRSCALPSQRT%DATA(:)

IF (YD_PERTURB%LTOVSCV) YD_PERTURB%TOVSCV(:) = 0.0_JPRB
IF (YD_PERTURB%NPARA>0) YD_PERTURB%PARAMS(:) = 0.0_JPRB
IF (.NOT.LELAM) CALL SETIMZERO(YDLAP,YDGEOMETRY%YRMP,YD_PERTURB)

write(0,*) 'supert end : ',sum(yd_perturb%data) 

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUPERT',1,ZHOOK_HANDLE)
END SUBROUTINE SUPERT
