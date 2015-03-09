SUBROUTINE EADD_PERT_SST(PS,PERRPS,KINJQ,KINIQ,KF)
!
!  ***EADD_PERT_SST***
!
!     PURPOSE.
!     --------
!     Generate an explicit random perturbation consistent with statistics
!     and add it to the SST field, LELAM case
!
!     METHOD.
!     -------
!     Use correlation model from non-periodic recursive filters
!
!     EXTERNALS.
!     ----------
!     SETRAN CALC_RECF_ALPHA APPLY_RECF2D APPLY_HPGAUSS2D
!
!     AUTHORS.
!     --------
!     Y. MICHEL   CNRM-GAME   June 2012

!     MODIFICATIONS.
!     --------------
!     Y. MICHEL   Use setran to initialize random seed
!     Y. MICHEL   Use given estimation of sigma_a -> with upper threshold
!     Y. MICHEL   HyperGaussian Correlation model
!
!-------------------------------------------------------------------------------

  USE PARKIND1  ,ONLY : JPIM     ,JPRB
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  USE YOMLUN   , ONLY : NULOUT
  USE YEMGEO   , ONLY : YREGEO
  USE YOMCLTC  , ONLY : ZSIGMA_A_SST,ZSIGMA_A_SST_TH,ZLENGTH_SCALE_SST, &
       & ZGAMMA_HP,NSEEDSST, ZINFL_PERT_SST, LLDEBUGPERTSST
  USE RANDOM_NUMBERS_MIX
  
  IMPLICIT NONE

  ! ARGUMENTS
  REAL(KIND=JPRB),    INTENT(INOUT) :: PS(:)           ! ARRAY TO BE PERTURBED
  REAL(KIND=JPRB),    INTENT(IN)    :: PERRPS(:)       ! SIGMAA OF ARRAY TO BE PERTURBED
  INTEGER(KIND=JPIM), INTENT(IN)    :: KINJQ, KINIQ    ! DIMENSIONS
  INTEGER(KIND=JPIM), INTENT(IN)    :: KF              ! SST or lake

  ! VARIABLES
  REAL(KIND=JPRB) :: ZHOOK_HANDLE
  REAL(KIND=JPRB) :: ZSCALING, ZLENGP

  TYPE(randomNumberStream) :: YL_RanNumStream

  INTEGER(KIND=JPIM) :: INORDER, IKLEN, JI, JJ, INPASSES, INOCTAVES
  INTEGER(KIND=JPIM) :: IUNITFORT

  REAL(KIND=JPRB), PARAMETER :: ZSEUIL=350.0_JPRB          ! THRESHOLD TO DEFINE MASK
  
  REAL(KIND=JPRB), ALLOCATABLE :: ZPERTGRID(:), ZALPHA(:)
  REAL(KIND=JPRB), ALLOCATABLE :: ZPERTGRID2D(:,:), ZSIGMAA(:,:)
!-------------------------------------------------------------------------------
#include "calc_recf_alpha.intfb.h"
#include "apply_recf2d.intfb.h"
#include "apply_hpgauss2d.intfb.h"
#include "setran.intfb.h"
#include "abor1.intfb.h"
!-------------------------------------------------------------------------------

!-------------------------------------------------------------------------------
!     1. INITIALIZE
!        -------------

  IF (LHOOK) CALL DR_HOOK('EADD_PERT_SST',0,ZHOOK_HANDLE)
  ASSOCIATE(EDELY=>YREGEO%EDELY, EDELX=>YREGEO%EDELX)
  WRITE(NULOUT,*)'WELCOME TO EADD_PERT_SST, LELAM CASE'
  IKLEN=KINIQ*KINJQ
  ! FOR COVARIANCE MODELS IF IN TROUBLE MAKE ORDER LOWER & PASSES HIGHER & OCTAVES LOWER
  INORDER=1
  INPASSES=6
  INOCTAVES=2
  ! TEST
  ! IF (KF==1 .AND. LLDEBUGPERTSST) CALL TEST_RECF(INORDER)

  ! FOR FORMATTED OUTPUT (debug)
  IF (KF==1) THEN
     IUNITFORT=74
  ENDIF

  ! ALLOCATE
  ALLOCATE(ZPERTGRID(IKLEN))
  ALLOCATE(ZALPHA(INORDER))
  ALLOCATE(ZPERTGRID2D(KINIQ,KINJQ))
  ALLOCATE(ZSIGMAA(KINIQ,KINJQ))
  ZALPHA(:)=0.0

  ! SIGMAA
  IF (KF==1) THEN
     ZSIGMAA = RESHAPE(PERRPS,(/KINIQ,KINJQ/))
     WHERE(ZSIGMAA>ZSEUIL) ZSIGMAA=0.
     WHERE(ZSIGMAA<0.) ZSIGMAA=0.
     ! UPPER THRESHOLD FOR SIGMAA
     WHERE(ZSIGMAA>ZSIGMA_A_SST_TH) ZSIGMAA=ZSIGMA_A_SST_TH
  ENDIF
 
!-------------------------------------------------------------------------------
!     2. GET PERTURBATION
!        -------------
  ! Get some random numbers
  CALL SETRAN(NSEEDSST,YL_RanNumStream)
  CALL GAUSSIAN_DISTRIBUTION(ZPERTGRID,YL_RanNumStream)
  ! Remove Spatial mean
  ZPERTGRID=ZPERTGRID-SUM(ZPERTGRID)/IKLEN
 
!-------------------------------------------------------------------------------
!     3. GET SCALING FACTOR
!        -------------
  ZPERTGRID2D(:,:)=0.0_JPRB
  ZPERTGRID2D(KINIQ/2,KINJQ/2)=1.0_JPRB
  ZLENGP = ZLENGTH_SCALE_SST/SQRT(EDELX**2.0+EDELY**2.0)
  WRITE(NULOUT,*)"ZLENGP =",ZLENGP

  ! apply recursive filters or hypergaussian
  IF (ZGAMMA_HP<=0.0) THEN
     CALL CALC_RECF_ALPHA(ZLENGP/SQRT(REAL(INPASSES,JPRB)),INORDER,ZALPHA)
     DO JI=1,INPASSES
        CALL APPLY_RECF2D(ZALPHA,ZPERTGRID2D,INORDER)
     ENDDO
  ELSE
     CALL APPLY_HPGAUSS2D(ZLENGP,ZGAMMA_HP,ZPERTGRID2D,INORDER,INPASSES,INOCTAVES)
  ENDIF

  IF (ZPERTGRID2D(KINIQ/2,KINJQ/2)>=0.0) THEN
     ZSCALING = SQRT(ZPERTGRID2D(KINIQ/2,KINJQ/2))
     WRITE(NULOUT,*)"ZSCALING =",ZSCALING

     ! WRITE SINGLE OBS TEST IN fort.74
     IF (KF==1 .AND. LLDEBUGPERTSST) THEN
        DO JI=1,KINIQ
           WRITE(IUNITFORT,'(F12.4)') (ZPERTGRID2D(JI,JJ)/(ZSCALING**2.0),JJ=1,KINJQ)
        ENDDO
     ENDIF

  ELSE
     CALL ABOR1('PROBLEM WITH RECURSIVE FILTERS IN EADD_PERT_SST')
  ENDIF

!-------------------------------------------------------------------------------
!     4. APPLY COVARIANCE MODEL
!        -------------

  ZPERTGRID2D = RESHAPE(ZPERTGRID,(/KINIQ,KINJQ/))
  IF (LLDEBUGPERTSST) THEN
     WRITE(NULOUT,*)"BEFORE FILTERING MAX ZPERTGRID2D =",MAXVAL(ZPERTGRID2D)
     WRITE(NULOUT,*)" PERT "
     DO JI=1,12
        WRITE(NULOUT,*)(ZPERTGRID2D(JI,JJ),JJ=1,12)
     ENDDO
  ENDIF

  !  apply recursive filters or hypergaussian
  IF (ZGAMMA_HP<=0.0) THEN
     CALL CALC_RECF_ALPHA(ZLENGP/SQRT(REAL(INPASSES,JPRB)),INORDER,ZALPHA)
     DO JI=1,INPASSES
        CALL APPLY_RECF2D(ZALPHA,ZPERTGRID2D,INORDER)
     ENDDO
  ELSE
     CALL APPLY_HPGAUSS2D(ZLENGP,ZGAMMA_HP,ZPERTGRID2D,INORDER,INPASSES,INOCTAVES)
  ENDIF

!!$  IF (LLDEBUGPERTSST) THEN
!!$     WRITE(NULOUT,*)"BEFORE SCALING MAX ZPERTGRID2D =",MAXVAL(ZPERTGRID2D)
!!$     WRITE(NULOUT,*)" PERT "
!!$     DO JI=1,12
!!$        WRITE(NULOUT,*)(ZPERTGRID2D(JI,JJ),JJ=1,12)
!!$     ENDDO
!!$  ENDIF

  ZPERTGRID2D=ZPERTGRID2D/ZSCALING

!!$  IF (LLDEBUGPERTSST) THEN
!!$     WRITE(NULOUT,*)"AFTER SCALING MAX ZPERTGRID2D =",MAXVAL(ZPERTGRID2D)
!!$     WRITE(NULOUT,*)" PERT "
!!$     DO JI=1,12
!!$        WRITE(NULOUT,*)(ZPERTGRID2D(JI,JJ),JJ=1,12)
!!$     ENDDO
!!$  ENDIF
    
  IF (KF==1) THEN
     WRITE(NULOUT,*)"SCALING BY VARYING SIGMA OF MAX=",MAXVAL(ZSIGMAA)
     ZPERTGRID2D(:,:)=ZSIGMAA(:,:)*ZPERTGRID2D(:,:)
  ELSE
     WRITE(NULOUT,*)"SCALING BY CONSTANT SIGMA=",ZSIGMA_A_SST
     ZPERTGRID2D=ZSIGMA_A_SST*ZPERTGRID2D(:,:)
  ENDIF

!-------------------------------------------------------------------------------
!     5. ADD PERTURBATION
!        -------------
  ! add masked perturbation
  ZPERTGRID = RESHAPE(ZPERTGRID2D,(/IKLEN/)) 
  WHERE(PS <= ZSEUIL) PS=PS+ZINFL_PERT_SST*ZPERTGRID
  ! deallocate
 
  DEALLOCATE(ZPERTGRID2D)
  DEALLOCATE(ZPERTGRID)
  DEALLOCATE(ZSIGMAA)
!-------------------------------------------------------------------------------
  END ASSOCIATE
  IF (LHOOK) CALL DR_HOOK('EADD_PERT_SST',1,ZHOOK_HANDLE)
END SUBROUTINE EADD_PERT_SST
