MODULE YOMCLTC

!****---------------------------------------------------------------------------
! NLONTC,NLATTC : size of the first input grid c931 data (reference SST analysis)
! LAKEFIELD : use a second field to describe some lakes Ts
! NLONTCLK,NLATTCLK : size of the second input grid c931 data (SST over lakes)
!****---------------------------------------------------------------------------
! LPERTSST: activates perturbation of SST field
! ZLENGTH_SCALE_SST: correlation lengthscale for perturbation model
! ZSIGMA_A_SST: amplitude of perturbation error for NESDIS/NCEP data
! ZINFL_PERT_SST: inflation factor
! ZGAMMA_HP: parameter of HyperGaussian in LAM correlation model
!****---------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM, JPRB

IMPLICIT NONE

SAVE

INTEGER(KIND=JPIM) :: NLONTC , NLATTC , NLONTCLK , NLATTCLK
LOGICAL :: LAKEFIELD
LOGICAL :: LPERTSST,LLDEBUGPERTSST
REAL(KIND=JPRB) :: ZLENGTH_SCALE_SST
REAL(KIND=JPRB) :: ZSIGMA_A_SST,ZSIGMA_A_SST_TH
REAL(KIND=JPRB) :: ZINFL_PERT_SST
REAL(KIND=JPRB) :: ZGAMMA_HP
INTEGER(KIND=JPIM) :: NSEEDSST
!****---------------------------------------------------------------------------
END MODULE YOMCLTC
