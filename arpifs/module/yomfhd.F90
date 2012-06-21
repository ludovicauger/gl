MODULE YOMFHD


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

! VARIABLES FOR FOURIER SPACE HORIZONTAL DIFFUSION.
!
! For more details about these variables see documentation about
! horizontal diffusion.
!
! RK(X)MN: contains the diffusion coefficient multiplied by the
!  timestep. 
!  (X) = D for divergence, V for vorticity,
!  T for temperature, Q for humidity, O3 for thermodynamic ozon,
!  S for passive scalars.
!
! RPWEN1 and RPWEN2: weights to compute some northern pole values
! RPWES1 and RPWES2: weights to compute some southern pole values
!     (not used currently)
! RFDH(Y): contains the coefficient of vertical dependency.
!  (Y)= DV for divergence, VR for vorticity, T for temperature,
!  Q for humidity, O3 for thermodynamic ozon, SV for passive
!  scalars, SP for surface pressure.
!
! RSCR(X): differences of sines of latitudes divided by diffusion
!  coefficient.
!  (X) = "empty blank" for divergence, V for vorticity,
!  T for temperature, Q for humidity, O3 for thermodynamic ozon,
!  S for passive scalars.
!
! RF(X)AL: matrical elements
! (X) = D for divergence, V for vorticity, T for temperature,
!  Q for humidity, O3 for thermodynamic ozon, SV for passive
!  scalars.
!
! LFGPHD: orders if Fourier space horizontal diffusion has to be
!  called after inverse Legendre transforms or not.
!
! RFDAAM - lower matrix element for each KM
!   (Note: this matrix is diagonal with equal elements, so only one element 
!           is stored)
!
REAL_B :: RKDMN
REAL_B :: RKVMN
REAL_B :: RKTMN
REAL_B :: RKQMN
REAL_B :: RKO3MN
REAL_B :: RKSMN
REAL_B :: RFHDSP
REAL_B :: RPWEN1
REAL_B :: RPWEN2
REAL_B :: RPWES1
REAL_B :: RPWES2
REAL_B,ALLOCATABLE:: RFHDVR(:)
REAL_B,ALLOCATABLE:: RFHDDV(:)
REAL_B,ALLOCATABLE:: RFHDT(:)
REAL_B,ALLOCATABLE:: RFHDQ(:)
REAL_B,ALLOCATABLE:: RFHDO3(:)
REAL_B,ALLOCATABLE:: RFHDSV(:)
REAL_B,ALLOCATABLE:: RSCR(:)
REAL_B,ALLOCATABLE:: RSCRV(:)
REAL_B,ALLOCATABLE:: RSCRT(:)
REAL_B,ALLOCATABLE:: RSCRQ(:)
REAL_B,ALLOCATABLE:: RSCRO3(:)
REAL_B,ALLOCATABLE:: RSCRS(:)
REAL_B,ALLOCATABLE:: RFDAAM(:,:)
REAL_B,ALLOCATABLE:: RFDAL(:,:,:,:)
REAL_B,ALLOCATABLE:: RFVAL(:,:,:,:)
REAL_B,ALLOCATABLE:: RFTAL(:,:,:,:)
REAL_B,ALLOCATABLE:: RFQAL(:,:,:,:)
REAL_B,ALLOCATABLE:: RFO3AL(:,:,:,:)
REAL_B,ALLOCATABLE:: RFSAL(:,:,:,:)
LOGICAL LFGPHD


END MODULE YOMFHD
