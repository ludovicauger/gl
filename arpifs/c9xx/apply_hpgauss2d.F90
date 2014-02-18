SUBROUTINE APPLY_HPGAUSS2D(PSIGMA,PGAMMA,PFIELD,KNORDER,KNPASSES,KNOCTAVES)
!
!    *APPLY_HPGAUSS2D*
!
!     PURPOSE.
!     --------
!     APPLY SEVERAL PASSES OF HOMOGENEOUS 2D RECURSIVE FILTER
!     TO CONVOLVE WITH FAT-TAILED HYPERGAUSSIANS
!
!     METHOD.
!     -------
!     from Purser, Wu, Parrish and Roberts MWR 2002 Part II
!      and Michel and Auligné MWR 2010
!
!     EXTERNALS.
!     ----------
!     APPLY_RECF2D
!
!     AUTHORS.
!     --------
!     Y. MICHEL - 2009 (WRF), 2012 (ARPEGE/IFS)
!
!     MODIFICATIONS.
!     --------------
!     Y. MICHEL add options for applying several passes of recursive filters
!
!-------------------------------------------------------------------------------

  USE PARKIND1  ,ONLY : JPIM     ,JPRB
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  USE YOMCST   , ONLY : RPI
  USE YOMLUN   , ONLY : NULOUT

  IMPLICIT NONE

  REAL(KIND=JPRB),     INTENT(IN)    :: PSIGMA
  REAL(KIND=JPRB),     INTENT(IN)    :: PGAMMA
  REAL(KIND=JPRB),     INTENT(INOUT) :: PFIELD(:,:)     ! ARRAY TO BE FILTERED.
  INTEGER(KIND=JPIM) , INTENT(IN)    :: KNORDER         ! ORDER OF THE RECURSIVE FILTER
  INTEGER(KIND=JPIM) , INTENT(IN)    :: KNPASSES        ! NUMBER OF RECURSIVE FILTER PASSES
  INTEGER(KIND=JPIM) , INTENT(IN)    :: KNOCTAVES       ! NUMBER OF OCTAVES FOR HYPERGAUSSIANS

  INTEGER(KIND=JPIM) :: JI, JJ
  INTEGER(KIND=JPIM) :: JIGRID, JJGRID

  REAL(KIND=JPRB), ALLOCATABLE :: ZFIELD(:,:), ZFIELDC(:,:)
  REAL(KIND=JPRB)    :: ZALPHA(1:KNORDER)
  REAL(KIND=JPRB)    :: ZSCALE, ZWEIGHT
  REAL(KIND=JPRB)    :: ZHOOK_HANDLE
  
#include "abor1.intfb.h"
#include "calc_recf_alpha.intfb.h"
#include "apply_recf2d.intfb.h"

  IF (LHOOK) CALL DR_HOOK('APPLY_HPGAUSS2D',0,ZHOOK_HANDLE)

  !-------------------------------------------------------------------------
  ! [1.0] Initialize
  !-------------------------------------------------------------------------
  IF (PSIGMA<=0.0 .OR. PGAMMA<=0.0) &
       & CALL ABOR1("Bad parameters in APPLY_HPGAUSS2D")
  JIGRID=SIZE(PFIELD,1)
  JJGRID=SIZE(PFIELD,2)
  ZSCALE=PSIGMA/(2.0_JPRB**KNOCTAVES)
  ALLOCATE(ZFIELD(1:JIGRID,1:JJGRID))
  ALLOCATE(ZFIELDC(1:JIGRID,1:JJGRID))
  ZFIELDC(:,:)=0.0_JPRB

  !-------------------------------------------------------------------------
  ! [2.0] Apply recursive filter in 2 directions
  !-------------------------------------------------------------------------
  DO JI=1,(6*KNOCTAVES+1)
     ZFIELD(:,:)=PFIELD(:,:)
     CALL CALC_RECF_ALPHA(ZSCALE/SQRT(REAL(KNPASSES,JPRB)),KNORDER,ZALPHA)
     DO JJ=1,KNPASSES
        CALL APPLY_RECF2D(ZALPHA,ZFIELD,KNORDER)
     ENDDO
     ZWEIGHT=1.0_JPRB/SQRT(2*RPI*PGAMMA)*&
          & EXP(-0.5_JPRB/PGAMMA*(LOG(ZSCALE)/LOG(2.0_JPRB)-LOG(PSIGMA)/LOG(2.0_JPRB))**2)
     WRITE(NULOUT,*) "HYPERGAUSSIAN 2D -> SCALE ",ZSCALE," WEIGHT ",ZWEIGHT
     ZFIELDC(:,:)=ZFIELDC(:,:)+ZWEIGHT*ZFIELD(:,:)
     ZSCALE=((2.0_JPRB)**(1.0_JPRB/3.0_JPRB))*ZSCALE
  ENDDO
  PFIELD(:,:)=ZFIELDC(:,:)

  IF (LHOOK) CALL DR_HOOK('APPLY_HPGAUSS2D',1,ZHOOK_HANDLE)

END SUBROUTINE APPLY_HPGAUSS2D

