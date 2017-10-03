SUBROUTINE GP_HORIZ_FLT(YDGEOMETRY,PTRUNC,PGP)
!-----------------------------------------------------------------------
!*** *GP_HORIZ_FLT* ***
!
!   Purpose:
!   --------
!      Apply a gridpoint filter with a given truncation
! 
!   Interface:
!   ----------
!      CALL GP_HORIZ_FLT(PTRUNC,PGP)
! 
!   Explicit arguments: 
!   --------------------           
!      PTRUNC : filtering truncation
!      PGP : gp field
!
!   Reference:
!   ----------
!
!   Author:
!   -------
!      Yann Michel
! 
!   Modifications:
!   --------------
!      Original   2017-03-01
!-----------------------------------------------------------------------
USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK,  ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LELAM
USE YOM_PLL_RECF, ONLY : INORDER,INPASSES
USE GEOMETRY_MOD , ONLY : GEOMETRY
!-----------------------------------------------------------------------
IMPLICIT NONE
!-----------------------------------------------------------------------
TYPE(GEOMETRY), INTENT(IN) :: YDGEOMETRY
REAL(KIND=JPRB),INTENT(IN) :: PTRUNC
REAL(KIND=JPRB),INTENT(INOUT) :: PGP(:)
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM) :: INM,IM,JN,JM,JMLOC,JIR
REAL(KIND=JPRB) :: ZLENGTH,ZAVGVAR
REAL(KIND=JPRB) :: ZALPHAH(INORDER)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-----------------------------------------------------------------------
#include "eapply_pll_recf.intfb.h"
!!$#include "extper_pll.intfb.h"
#include "calc_recf_alpha.intfb.h"
#include "horiz_avg.intfb.h"
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GP_HORIZ_FLT',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------
IF (.NOT. LELAM) CALL ABOR1('GP_HORIZ_FLT: ONLY FOR PLANE GEOMETRY')
!-----------------------------------------------------------------------
IF (PTRUNC.LE.TINY(0.0_JPRB)) THEN
   !* Compute mean
   CALL HORIZ_AVG(YDGEOMETRY,PGP,ZAVGVAR)
   PGP=ZAVGVAR
ELSE
   !* Lengthscale
   ZLENGTH=MIN(YDGEOMETRY%YRDIM%NDLSUR,YDGEOMETRY%YRDIM%NDGLG)/PTRUNC
   !* Coefficients of the recursive filter
   CALL CALC_RECF_ALPHA(ZLENGTH/SQRT(REAL(INPASSES,JPRB)),INORDER,ZALPHAH)
   !* Filter
   CALL EAPPLY_PLL_RECF(YDGEOMETRY,PGP,ZALPHAH)
   !* Apply biperiodization
!!$   CALL EXTPER_PLL(PGP)
ENDIF
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GP_HORIZ_FLT',1,ZHOOK_HANDLE)
!-----------------------------------------------------------------------
END SUBROUTINE GP_HORIZ_FLT
