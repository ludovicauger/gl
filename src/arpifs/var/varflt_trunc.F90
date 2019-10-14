SUBROUTINE VARFLT_TRUNC(YDGEOMETRY,PTRUNC,PGPVAR)
!-----------------------------------------------------------------------
!*** *VARFLT_TRUNC* ***
!
!   Purpose.
!   --------
!      Spectral filtering of grid-point variance
!      with a given truncation
! 
!   Interface.
!   ----------
!      CALL VARFLT_TRUNC(YDGEOMETRY,PTRUNC,PGPVAR)
! 
!   Explicit arguments : 
!   --------------------    
!      YDGEOMETRY : geometry type   
!      PTRUNC : filtering truncation
!      PGPVAR : horizontal variance (in grid-point space) to filter
!
!   Reference.
!   ----------
!      Raynaud et al. QJRMS 2009
!
!   Author.
!   ------- 
!      Laure Raynaud (originally in SUJBVARENS)
! 
!   Modifications.
!   --------------
!      Original   09-
!      Modified   09-11-25 S.Martinez - Fix norms violations
!      Modified   15-04-17 B. Menetrier
!                - Reorganization of variance filtering
!               2017-03-20   Y. Michel   filtering with gridpoint recursive filters
!-----------------------------------------------------------------------
USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK,  ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LELAM
USE GEOMETRY_MOD, ONLY : GEOMETRY
USE YOMJG,    ONLY : JB_STRUCT
!-----------------------------------------------------------------------
IMPLICIT NONE
!-----------------------------------------------------------------------
TYPE(GEOMETRY),INTENT(IN) :: YDGEOMETRY
REAL(KIND=JPRB),INTENT(IN) :: PTRUNC
REAL(KIND=JPRB),INTENT(INOUT) :: PGPVAR(:,:)
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM) :: JKGLO, ISTC, IENDC, IBL, JROF
REAL(KIND=JPRB),ALLOCATABLE :: ZGPVAR(:,:), ZSPVAR(:,:)
REAL(KIND=JPRB) :: ZAVGVAR, ZAVGVARPOST
REAL(KIND=JPRB) :: ZHOOK_HANDLE
LOGICAL         :: LL_COS_SQUARED
!-----------------------------------------------------------------------
#include "reespe.intfb.h"
#include "speree.intfb.h"
#include "ereespe.intfb.h"
#include "esperee.intfb.h"
#include "horiz_flt.intfb.h"
#include "gp_horiz_flt.intfb.h"
#include "horiz_avg.intfb.h"
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('VARFLT_TRUNC',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDGEM=>YDGEOMETRY%YRGEM)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, NGPTOT=>YDGEM%NGPTOT, NSPEC2=>YDDIM%NSPEC2)
!-----------------------------------------------------------------------
!* Initialization
ALLOCATE(ZGPVAR(NGPTOT,1))
ALLOCATE(ZSPVAR(1,NSPEC2))
LL_COS_SQUARED=.FALSE.
!-----------------------------------------------------------------------
!* 2D to 1D
DO JKGLO=1,NGPTOT,NPROMA
  ISTC=1
  IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1
  DO JROF=ISTC,IENDC
    ZGPVAR(JKGLO-1+JROF,1)=PGPVAR(JROF,IBL)
  ENDDO
ENDDO
!-----------------------------------------------------------------------
!* Variance in spectral space
IF (LELAM) THEN
  CALL EREESPE(YDGEOMETRY,1,1,ZSPVAR,ZGPVAR)
ELSE
  CALL REESPE(YDGEOMETRY,1,1,ZSPVAR,ZGPVAR)
ENDIF
!-----------------------------------------------------------------------
IF (LELAM .AND. JB_STRUCT%CONFIG%LGP_FLTBGCALC) THEN
   !* Gridpoint Filtering
   CALL HORIZ_AVG(YDGEOMETRY,ZGPVAR(:,1),ZAVGVAR)
   ZGPVAR=ZGPVAR-ZAVGVAR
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
!-----------------------------------------------------------------------
!* 1D to 2D
DO JKGLO=1,NGPTOT,NPROMA
  ISTC=1
  IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1
  DO JROF=ISTC,IENDC
    PGPVAR(JROF,IBL)=ZGPVAR(JKGLO-1+JROF,1)
  ENDDO
ENDDO
!-----------------------------------------------------------------------
!* Memory release
DEALLOCATE(ZGPVAR)
DEALLOCATE(ZSPVAR)
!-----------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('VARFLT_TRUNC',1,ZHOOK_HANDLE)
!-----------------------------------------------------------------------
END SUBROUTINE VARFLT_TRUNC
!-----------------------------------------------------------------------
