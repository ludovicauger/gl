SUBROUTINE TEST_RECF(KNORDER)
!
!    *TEST_RECF*
!
!     PURPOSE.
!     --------
!     TEST RECURSIVE FILTERS
!
!     METHOD.
!     -------
!     from Purser, Wu, Parrish and Roberts MWR 2002 Part I
!      and Michel and Auligné MWR 2010
!
!     EXTERNALS.
!     ----------
!     
!
!     AUTHORS.
!     --------
!     Y. MICHEL - 2009 (WRF), 2012 (ARPEGE/IFS)
!
!     MODIFICATIONS.
!     --------------
!
!-------------------------------------------------------------------------------

  USE PARKIND1  ,ONLY : JPIM     ,JPRB
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  USE YOMLUN   , ONLY : NULOUT

  IMPLICIT NONE

  INTEGER(KIND=JPIM), INTENT(IN)  :: KNORDER          ! ORDER OF THE RECURSIVE FILTER

  INTEGER(KIND=JPIM) :: JI,JJ,JC
  INTEGER(KIND=JPIM) :: INOCTAVES, INPASSES
  INTEGER(KIND=JPIM) :: JNGRID
  REAL(KIND=JPRB)    :: ZSCALE, ZGAMMA

  REAL(KIND=JPRB), ALLOCATABLE :: ZFIELD1D(:,:)
  REAL(KIND=JPRB), ALLOCATABLE :: ZFIELD2D(:,:)
  REAL(KIND=JPRB), ALLOCATABLE :: ZALPHA(:)
  REAL(KIND=JPRB)    :: ZHOOK_HANDLE

#include "calc_recf_alpha.intfb.h"
#include "apply_recf1d.intfb.h"
#include "apply_recf2d.intfb.h"
#include "apply_hpgauss1d.intfb.h"
#include "apply_hpgauss2d.intfb.h"

  IF (LHOOK) CALL DR_HOOK('TEST_RECF',0,ZHOOK_HANDLE)
  
  !-------------------------------------------------------------------------
  ! 1.0 Initialize
  !-------------------------------------------------------------------------
  JNGRID=100
  ZSCALE=5.0_JPRB
  ALLOCATE(ZFIELD1D(1:JNGRID,1:3))
  ALLOCATE(ZFIELD2D(1:JNGRID,1:JNGRID))
  ALLOCATE(ZALPHA(1:KNORDER))
  !-------------------------------------------------------------------------
  ! 2.0 TEST 1D VERSION
  !-------------------------------------------------------------------------
  ZFIELD1D(:,:)=0.0_JPRB
  ZFIELD1D(JNGRID/2,:)=1.0_JPRB
  CALL CALC_RECF_ALPHA(ZSCALE,KNORDER,ZALPHA)
  WRITE(NULOUT,*) "TEST_RECF:: SCALE=",ZSCALE," ALPHA=",(ZALPHA(JC),JC=1,KNORDER)
  CALL APPLY_RECF1D(ZALPHA,ZFIELD1D(:,1),JNGRID,KNORDER)
  WRITE(NULOUT,*) "RESULT OF ONE PASS OF 1D RECURSIVE FILTER"
  DO JI=1,JNGRID
     WRITE(NULOUT,*) ZFIELD1D(JI,1)
  ENDDO
  !-------------------------------------------------------------------------
  ! 2.0 TEST 1D HYPERGAUSSIAN VERSION
  !-------------------------------------------------------------------------
  ZFIELD1D(:,:)=0.0_JPRB
  ZFIELD1D(JNGRID/2,:)=1.0_JPRB
  ZGAMMA=1.5_JPRB
  WRITE(NULOUT,*) "TEST_RECF:: SCALE=",ZSCALE," GAMMA=",ZGAMMA
  INOCTAVES=2
  INPASSES=1
  CALL APPLY_HPGAUSS1D(ZSCALE,ZGAMMA,ZFIELD1D(:,1),KNORDER,INPASSES,INOCTAVES)
  INOCTAVES=2
  INPASSES=5
  CALL APPLY_HPGAUSS1D(ZSCALE,ZGAMMA,ZFIELD1D(:,2),KNORDER,INPASSES,INOCTAVES)
  INOCTAVES=3
  INPASSES=1
  CALL APPLY_HPGAUSS1D(ZSCALE,ZGAMMA,ZFIELD1D(:,3),KNORDER,INPASSES,INOCTAVES)
  WRITE(NULOUT,*) "RESULT OF ONE PASS OF 1D HYPERGAUSSIAN"
  DO JI=1,JNGRID
     WRITE(NULOUT,*) (ZFIELD1D(JI,JJ),JJ=1,3)
  ENDDO
  !-------------------------------------------------------------------------
  ! 4.0 TEST 2D VERSION
  !-------------------------------------------------------------------------
  ZFIELD2D(:,:)=0.0_JPRB
  ZFIELD2D(JNGRID/2,JNGRID/2)=1.0_JPRB
  CALL APPLY_RECF2D(ZALPHA,ZFIELD2D,KNORDER)
  WRITE(NULOUT,*) "RESULT OF ONE PASS OF 2D RECURSIVE FILTER, CUT X"
  DO JI=1,JNGRID
     WRITE(NULOUT,*) ZFIELD2D(JI,JNGRID/2)
  ENDDO
  WRITE(NULOUT,*) "RESULT OF ONE PASS OF 2D RECURSIVE FILTER, CUT Y"
  DO JJ=1,JNGRID
     WRITE(NULOUT,*) ZFIELD2D(JNGRID/2,JJ)
  ENDDO
  !-------------------------------------------------------------------------
  ! 5.0 TEST 2D HYPERGAUSSIAN VERSION
  !-------------------------------------------------------------------------
  ZFIELD2D(:,:)=0.0_JPRB
  ZFIELD2D(JNGRID/2,JNGRID/2)=1.0_JPRB  
  ZGAMMA=1.5_JPRB
  INOCTAVES=2
  INPASSES=1
  CALL APPLY_HPGAUSS2D(ZSCALE,ZGAMMA,ZFIELD2D,KNORDER,INPASSES,INOCTAVES)
  WRITE(NULOUT,*) "RESULT OF ONE PASS OF 2D HYPERGAUSSIAN, CUT X"
  DO JI=1,JNGRID
     WRITE(NULOUT,*) ZFIELD2D(JI,JNGRID/2)
  ENDDO
  WRITE(NULOUT,*) "RESULT OF ONE PASS OF 2D HYPERGAUSSIAN, CUT Y"
  DO JJ=1,JNGRID
     WRITE(NULOUT,*) ZFIELD2D(JNGRID/2,JJ)
  ENDDO

  IF (LHOOK) CALL DR_HOOK('TEST_RECF',1,ZHOOK_HANDLE)

!-------------------------------------------------------------------------------
END SUBROUTINE TEST_RECF
