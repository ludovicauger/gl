SUBROUTINE ADD_PERT_SST(YDGEOMETRY,PSST,PERRSST,KTOGOS,KF)
!
!  ***ADD_PERT_SST***
!
!     PURPOSE.
!     --------
!     Generate an explicit random perturbation consistent with statistics
!     and add it to the SST field
!
!     METHOD.
!     -------
!     Use correlation model from GEN_CORR_PERT
!
!     EXTERNALS.
!     ----------
!     SETRAN  GEN_CORR_PERT
!
!     AUTHORS.
!     --------
!     Y. MICHEL   CNRM-GAME   June 2012   (ARPEGE/IFS version)
!
!     MODIFICATIONS.
!     --------------
!     Y. MICHEL   Use given estimation of sigma_a -> with upper threshold
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!
!-------------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
  USE PARKIND1  ,ONLY : JPIM     ,JPRB
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  USE YOMLUN   , ONLY : NULOUT
  USE YOMCLTC  , ONLY : ZSIGMA_A_SST, ZSIGMA_A_SST_TH, ZLENGTH_SCALE_SST, NSEEDSST, ZINFL_PERT_SST

  USE RANDOM_NUMBERS_MIX
  
  IMPLICIT NONE

  ! ARGUMENTS
TYPE(GEOMETRY), INTENT(INOUT)          :: YDGEOMETRY
  REAL(KIND=JPRB),    INTENT(INOUT) :: PSST(:)          ! ARRAY TO BE PERTURBED
  REAL(KIND=JPRB),    INTENT(INOUT) :: PERRSST(:)       ! SIGMAA OF ARRAY TO BE PERTURBED
  INTEGER(KIND=JPIM), INTENT(IN)    :: KTOGOS           ! DIMENSIONS
  INTEGER(KIND=JPIM), INTENT(IN)    :: KF               ! SST or lake

  ! VARIABLES
  REAL(KIND=JPRB) :: ZHOOK_HANDLE
  TYPE(RANDOMNUMBERSTREAM), ALLOCATABLE :: YL_RANNUMSTREAM(:)
  REAL(KIND=JPRB), PARAMETER :: ZSEUIL=350.0_JPRB       ! THRESHOLD TO DEFINE MASK
  REAL(KIND=JPRB), ALLOCATABLE :: ZGRIDL(:,:,:)
  
!-------------------------------------------------------------------------------
#include "gen_corr_pert.intfb.h"
#include "setran.intfb.h"
!-------------------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('ADD_PERT_SST',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
  ASSOCIATE(NGPTOT=>YDGEM%NGPTOT, NGPTOTG=>YDGEM%NGPTOTG)

!-------------------------------------------------------------------------------
!     1. INITIALIZE
!        -------------
 
  WRITE(NULOUT,*) ' ADD_PERT_SST -> KTOGOS=',KTOGOS,&
       & ' SIZE PSST ', SIZE(PSST,1)
  WRITE(NULOUT,*) ' NGPTOT=',NGPTOT,' NGPTOTG=',NGPTOTG
  ALLOCATE(YL_RANNUMSTREAM(1))

!-------------------------------------------------------------------------------
!     2. CALL GEN_CORR_PERT
!        -------------

  CALL SETRAN(NSEEDSST,YL_RANNUMSTREAM(1))
  ALLOCATE(ZGRIDL(KTOGOS,1,1))
  WRITE(NULOUT,*) ' CALLING GEN_CORR_PERT'
  CALL GEN_CORR_PERT(YDGEOMETRY,ZGRIDL,ZLENGTH_SCALE_SST,'SCALAR',YDSTREAM=YL_RANNUMSTREAM(1))

!-------------------------------------------------------------------------------
!     3. ADD PERTURBATION TO PSST
!        -------------

  IF (KF==1) THEN
     WHERE(PERRSST>ZSEUIL) PERRSST=0.
     WHERE(PERRSST<0.) PERRSST=0.
     ! UPPER THRESHOLD FOR SIGMAA
     WHERE(PERRSST>ZSIGMA_A_SST_TH) PERRSST=ZSIGMA_A_SST_TH
     WHERE(PSST(1:KTOGOS)<ZSEUIL) PSST(1:KTOGOS)=PSST(1:KTOGOS)+&
          & ZINFL_PERT_SST*PERRSST(1:KTOGOS)*ZGRIDL(1:KTOGOS,1,1)
  ELSE
     WHERE(PSST(1:KTOGOS)<ZSEUIL) PSST(1:KTOGOS)=PSST(1:KTOGOS)+&
          & ZINFL_PERT_SST*ZSIGMA_A_SST*ZGRIDL(1:KTOGOS,1,1)
  ENDIF
  DEALLOCATE(YL_RANNUMSTREAM)
  DEALLOCATE(ZGRIDL)
!-------------------------------------------------------------------------------

  END ASSOCIATE
  END ASSOCIATE
  IF (LHOOK) CALL DR_HOOK('ADD_PERT_SST',1,ZHOOK_HANDLE)

END SUBROUTINE ADD_PERT_SST
