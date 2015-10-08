SUBROUTINE PCGBFGS(YDGEOMETRY,YDFIELDS,YDMTRAJ,YD_PX,YD_PRHS,KMAXITER,PGREDUC,YD_PSY,KPDIM,KNP,KIP,YDVARBC)

!-----------------------------------------------------------------------

!  *PCGBFGS* - Solves OPM(px)=prhs

!  Purpose
!  -------
!      To solve OPM(px)=prhs using preconditioned conjugate gradients.
!      Preconditioning is done using the BFGS method.

!  Explicit Arguments
!   ------------------
!            px      = first guess at solution
!            prhs    = right hand sides
!            kmaxiter = maximum number of iterations to be performed
!            pgreduc = required reduction in residual norm
!            psy     = array to hold BFGS pairs
!            kpdim   = maximum nuber of BFGS pairs
!            knp      = number of BFGS pairs
!                     (set to 0 first call, leave untouched thereafter)
!            kip      = index of last BFGS pair
!                     (set to 0 first call, leave untouched thereafter)

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        Generalized conjugate gradients with variable preconditioner.
!        (Algorithm 5(a) on page 549 of "Iteratve Solution Methods",
!         Axelsson (1994) Cambridge University Press.)

!     Externals.
!     ----------
!          DISTRIBUTED_VECTORS_MIX
!          OPM
!          BFGS
!          ABOR1

!     Reference.
!     ----------
!     See documentation

!     Author.
!     -------
!        Mike Fisher *ECMWF*

!     Modifications.
!     --------------
!        Original : 97-11-14
!        Y.Tremolet   02-08-08  Use control_vectors.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      A. Geer      27-Jul-2015   VarBC is now an object passed by argument, for OOPS
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

!-----------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE CONTROL_VECTORS
USE VARBC_CLASS, ONLY : CLASS_VARBC

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)       :: YDGEOMETRY
TYPE(FIELDS), INTENT(INOUT)      :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT)       :: YDMTRAJ
INTEGER(KIND=JPIM),INTENT(IN)    :: KPDIM 
TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YD_PX 
TYPE(CONTROL_VECTOR),INTENT(IN)    :: YD_PRHS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KMAXITER 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGREDUC 
TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YD_PSY(KPDIM,2) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KNP 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KIP
TYPE(CLASS_VARBC), INTENT(INOUT) :: YDVARBC
TYPE(CONTROL_VECTOR) :: YL_ZR,YL_ZW
TYPE(CONTROL_VECTOR), DIMENSION(0:KMAXITER) :: YL_ZD,YL_ZG

INTEGER(KIND=JPIM) :: J,ITER
REAL(KIND=JPRB)    :: ZROK,ZDOT,ZALPHA,ZPS,ZBETA
REAL(KIND=JPRB)    :: ZGAMMA(0:KMAXITER)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "bfgs.intfb.h"
#include "opm.intfb.h"

IF (LHOOK) CALL DR_HOOK('PCGBFGS',0,ZHOOK_HANDLE)
CALL ALLOCATE_CTLVEC(YL_ZD(0))
CALL ALLOCATE_CTLVEC(YL_ZG(0))
CALL ALLOCATE_CTLVEC(YL_ZR)
CALL ALLOCATE_CTLVEC(YL_ZW)

IF (DOT_PRODUCT (YD_PX,YD_PX)  /=  0.0_JPRB) THEN
  CALL OPM(YDGEOMETRY,YDFIELDS,YDMTRAJ,YD_PX,YL_ZR,YDVARBC)
  YL_ZR%DATA = YL_ZR%DATA - YD_PRHS%DATA
ELSE
  YL_ZR%DATA = -YD_PRHS%DATA
ENDIF

ZROK = DOT_PRODUCT(YL_ZR,YL_ZR)
WRITE (NULOUT,*) 'pcgbfgs: initial residual=',ZROK
ZROK = PGREDUC*PGREDUC*ZROK

YL_ZD(0)%DATA = -YL_ZR%DATA

ITER=1
ITER_LOOP: DO
  CALL OPM(YDGEOMETRY,YDFIELDS,YDMTRAJ,YL_ZD(ITER-1),YL_ZG(ITER-1),YDVARBC)
  ZGAMMA(ITER-1) = DOT_PRODUCT(YL_ZD(ITER-1),YL_ZG(ITER-1))

  ZALPHA = -DOT_PRODUCT(YL_ZR,YL_ZD(ITER-1))/ZGAMMA(ITER-1)

  KNP = MIN(KPDIM,KNP+1)
  KIP = 1+MOD(KIP,KPDIM)
  YD_PSY(KIP,1) = YD_PX
  YD_PSY(KIP,2) = YL_ZR

  YD_PX%DATA = YD_PX%DATA + ZALPHA*YL_ZD(ITER-1)%DATA
  YL_ZR%DATA = YL_ZR%DATA + ZALPHA*YL_ZG(ITER-1)%DATA

  ZDOT = DOT_PRODUCT(YL_ZR,YL_ZR)
  WRITE (NULOUT,*) 'pcgbfgs: iteration ',ITER,' residual=',ZDOT

  YD_PSY(KIP,1)%DATA = YD_PX%DATA - YD_PSY(KIP,1)%DATA
  YD_PSY(KIP,2)%DATA = YL_ZR%DATA - YD_PSY(KIP,2)%DATA
  ZPS = DOT_PRODUCT(YD_PSY(KIP,1),YD_PSY(KIP,2))
  IF (ZPS <= 0.0_JPRB) THEN
    WRITE (NULOUT,*) 'pcgbfgs error: zps=',ZPS
    CALL ABOR1('pcgbfgs: negative zps')
  ENDIF
  ZPS = 1.0_JPRB/SQRT(ZPS)
  YD_PSY(KIP,1)%DATA = ZPS*YD_PSY(KIP,1)%DATA
  YD_PSY(KIP,2)%DATA = ZPS*YD_PSY(KIP,2)%DATA

  IF (ITER >= KMAXITER .OR. DOT_PRODUCT(YL_ZR,YL_ZR)  <=  ZROK) EXIT

  CALL BFGS (YL_ZR,YL_ZW,YD_PSY,KPDIM,KNP,KIP)

  CALL ALLOCATE_CTLVEC(YL_ZD(ITER))
  CALL ALLOCATE_CTLVEC(YL_ZG(ITER))

  YL_ZD(ITER)%DATA = -YL_ZW%DATA

  DO J=0,ITER-1
    ZBETA = DOT_PRODUCT(YL_ZW,YL_ZG(J))/ZGAMMA(J)
    YL_ZD(ITER)%DATA = YL_ZD(ITER)%DATA + ZBETA*YL_ZD(J)%DATA
  ENDDO

  ITER = ITER+1
ENDDO ITER_LOOP

DO J=ITER-1,0,-1
  CALL DEALLOCATE_CTLVEC(YL_ZG(J))
  CALL DEALLOCATE_CTLVEC(YL_ZD(J))
ENDDO
CALL DEALLOCATE_CTLVEC(YL_ZW)
CALL DEALLOCATE_CTLVEC(YL_ZR)

IF (LHOOK) CALL DR_HOOK('PCGBFGS',1,ZHOOK_HANDLE)
END SUBROUTINE PCGBFGS
