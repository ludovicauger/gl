SUBROUTINE VARFLT_CRT(YDGEOMETRY,KMEMBERS,KITER,PGPVAR,PTRUNC,PGPM4,LDNSMAXT)
!-----------------------------------------------------------------------
!*** *VARFLT_CRT* ***
!
!   Purpose:
!   --------
!      Apply a spectral filter to variances using a
!      dichotomy method to compute 'optimal' truncations.
! 
!   Interface:
!   ----------
!      CALL VARFLT_CRT(YDGEOMETRY,KMEMBERS,KITER,PGPVAR,PTRUNC,PGPM4,LDNSMAXT)
! 
!   Explicit arguments: 
!   --------------------       
!      YDGEOMETRY : geometry type       
!      KMEMBERS : ensemble size
!      KITER : number of iterations for the dichotomy method
!      PGPVAR : horizontal variance (in grid-point space) to filter
!      PTRUNC : filtering 'optimal' truncation
!      PGPM4 : fourth-order moment used for non-Gaussian filtering (optional)
!      LDNSMAXT : enforce explicit limit NSMAXT on truncation
!
!   Reference:
!   ----------
!      Ménétrier et. al. MWR 2015 Part I
!
!   Author:
!   -------
!      Benjamin Ménétrier and Yann Michel
! 
!   Modifications:
!   --------------
!      Original   15-04-17
!               2015-07-28 - Y. Michel: put explicit limit NSMAXT on truncation
!              2017 -03-20   Y. Michel   filtering with gridpoint recursive filters
!-----------------------------------------------------------------------
USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK,  ONLY : LHOOK, DR_HOOK
USE YOMJG,    ONLY : JB_STRUCT
USE YOMCT0   , ONLY : LELAM
USE GEOMETRY_MOD, ONLY : GEOMETRY
!-----------------------------------------------------------------------
IMPLICIT NONE
!-----------------------------------------------------------------------
TYPE(GEOMETRY),INTENT(IN) :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN) :: KMEMBERS
INTEGER(KIND=JPIM),INTENT(IN) :: KITER
REAL(KIND=JPRB),INTENT(INOUT) :: PGPVAR(:,:)
REAL(KIND=JPRB),INTENT(OUT)   :: PTRUNC
REAL(KIND=JPRB),INTENT(IN),   OPTIONAL :: PGPM4(:,:)
LOGICAL, INTENT(IN),   OPTIONAL :: LDNSMAXT
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM) :: ITER, JKGLO, ISTC, IENDC, IBL, JROF
REAL(KIND=JPRB),ALLOCATABLE :: ZGPVARINIT(:,:), ZSPVARINIT(:,:), ZGPVAR(:,:), ZSPVAR(:,:), ZGPM4(:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZTRUNCDELTA, ZVARSQAVG, ZM4AVG, ZPROD, ZCRIT
REAL(KIND=JPRB) :: ZAVGVAR,ZAVGVARPOST
LOGICAL         :: LLNONGAUSSIAN, LL_COS_SQUARED
!-----------------------------------------------------------------------
#include "reespe.intfb.h"
#include "speree.intfb.h"
#include "ereespe.intfb.h"
#include "esperee.intfb.h"
#include "horiz_flt.intfb.h"
#include "horiz_avg.intfb.h"
#include "gp_horiz_flt.intfb.h"
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('VARFLT_CRT',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDGEM=>YDGEOMETRY%YRGEM)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, NGPTOT=>YDGEM%NGPTOT, NSPEC2=>YDDIM%NSPEC2, &
     & NSMAX=>YDDIM%NSMAX, NSMAXT=>JB_STRUCT%CONFIG%NSMAXT)
!-----------------------------------------------------------------------
!* Use positive filter
LL_COS_SQUARED=.FALSE.
IF (PRESENT(PGPM4)) THEN
   LLNONGAUSSIAN=.TRUE.
ELSE
   LLNONGAUSSIAN=.FALSE.
ENDIF

!* Initialization to zero
ALLOCATE(ZGPVARINIT(NGPTOT,1))
ALLOCATE(ZSPVARINIT(1,NSPEC2))
ALLOCATE(ZGPVAR(NGPTOT,1))
ALLOCATE(ZSPVAR(1,NSPEC2))
ZGPVARINIT=0.0_JPRB
ZSPVARINIT=0.0_JPRB
ZGPVAR=0.0_JPRB
ZSPVAR=0.0_JPRB
IF (LLNONGAUSSIAN) THEN
   ALLOCATE(ZGPM4(NGPTOT,1))
   ZGPM4=0.0_JPRB
ENDIF

!* Initial truncation
PTRUNC=0.5*REAL(NSMAX,JPRB)
ZTRUNCDELTA=PTRUNC

!* 2D to 1D
DO JKGLO=1,NGPTOT,NPROMA
  ISTC=1
  IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1
  DO JROF=ISTC,IENDC
    ZGPVARINIT(JKGLO-1+JROF,1)=PGPVAR(JROF,IBL)
    IF (LLNONGAUSSIAN) THEN
      ZGPM4(JKGLO-1+JROF,1)=PGPM4(JROF,IBL)
    ENDIF
  ENDDO
ENDDO

!* Mean of squared variance
CALL HORIZ_AVG(YDGEOMETRY,ZGPVARINIT(:,1)**2,ZVARSQAVG)

!* Mean of Fourth-order moment
IF (LLNONGAUSSIAN) THEN
   CALL HORIZ_AVG(YDGEOMETRY,ZGPM4(:,1),ZM4AVG)
ENDIF

!* Initial variance in spectral space
IF (LELAM) THEN
  CALL EREESPE(YDGEOMETRY,1,1,ZSPVARINIT,ZGPVARINIT)
ELSE
  CALL REESPE(YDGEOMETRY,1,1,ZSPVARINIT,ZGPVARINIT)
ENDIF

!* Dichotomy Loop
DO ITER=1,KITER
  !* Set to initial value
  ZSPVAR=ZSPVARINIT
   
  IF (LELAM .AND. JB_STRUCT%CONFIG%LGP_FLTBGCALC) THEN
     !* Gridpoint Filtering
     CALL HORIZ_AVG(YDGEOMETRY,ZGPVARINIT(:,1),ZAVGVAR)
     ZGPVAR=ZGPVARINIT-ZAVGVAR
     CALL GP_HORIZ_FLT(YDGEOMETRY,PTRUNC,ZGPVAR(:,1))
     CALL HORIZ_AVG(YDGEOMETRY,ZGPVAR(:,1),ZAVGVARPOST)
     ZGPVAR=ZGPVAR-ZAVGVARPOST+ZAVGVAR
  ELSE
     !* Spectral Filtering
     CALL HORIZ_FLT(YDGEOMETRY,PTRUNC,ZSPVAR,LL_COS_SQUARED)
     !* Back to grid-point space
     IF (LELAM) THEN
        CALL ESPEREE(YDGEOMETRY,1,1,ZSPVAR,ZGPVAR)
     ELSE
        CALL SPEREE(YDGEOMETRY,1,1,ZSPVAR,ZGPVAR)
     ENDIF
  ENDIF
  
  !* Criterion estimation
  CALL HORIZ_AVG(YDGEOMETRY,ZGPVAR(:,1)*ZGPVARINIT(:,1),ZPROD)

  IF (LLNONGAUSSIAN) THEN
    !* General case
    ZCRIT=ZVARSQAVG - REAL(KMEMBERS*(KMEMBERS-2)*(KMEMBERS-3),JPRB)/ & 
         & REAL((KMEMBERS-1)*(KMEMBERS**2-3*KMEMBERS+3),JPRB)*ZPROD &
         & - REAL(KMEMBERS**2,JPRB)/REAL((KMEMBERS-1)*(KMEMBERS**2-3*KMEMBERS+3),JPRB)*ZM4AVG
  ELSE
    !* Gaussian case
    ZCRIT=ZVARSQAVG - REAL(KMEMBERS+1,JPRB)/REAL(KMEMBERS-1,JPRB)*ZPROD
  ENDIF

  !* Test
  IF(ZCRIT<0.0) THEN
    !* Stronger filtering
    ZTRUNCDELTA=-0.5_JPRB*ABS(ZTRUNCDELTA)
  ELSE
    !* Lighter filtering
    ZTRUNCDELTA=0.5_JPRB*ABS(ZTRUNCDELTA)
  ENDIF
  PTRUNC=PTRUNC + ZTRUNCDELTA

  !* Impose NSMAXT limit 
  IF (PRESENT(LDNSMAXT) .AND. LDNSMAXT) PTRUNC=MIN(REAL(NSMAXT,JPRB),PTRUNC)
ENDDO

!* 1D to 2D
DO JKGLO=1,NGPTOT,NPROMA
  ISTC=1
  IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1
  DO JROF=ISTC,IENDC
    PGPVAR(JROF,IBL)=ZGPVAR(JKGLO-1+JROF,1)
  ENDDO
ENDDO

!* Memory release
DEALLOCATE(ZGPVARINIT)
DEALLOCATE(ZSPVARINIT)
DEALLOCATE(ZGPVAR)
DEALLOCATE(ZSPVAR)
IF (LLNONGAUSSIAN) DEALLOCATE(ZGPM4)
!-----------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('VARFLT_CRT',1,ZHOOK_HANDLE)
!-----------------------------------------------------------------------
END SUBROUTINE VARFLT_CRT
!-----------------------------------------------------------------------

