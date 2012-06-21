MODULE YOMFHD

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

! VARIABLES FOR FOURIER SPACE HORIZONTAL DIFFUSION.

! For more details about these variables see documentation about
! horizontal diffusion.

! RK(X)MN: contains the diffusion coefficient multiplied by the
!  timestep. 
!  (X) = D for divergence, V for vorticity,
!  T for temperature, Q for humidity, O3 for thermodynamic ozon,
!  S for passive scalars.

! RPWEN1 and RPWEN2: weights to compute some northern pole values
! RPWES1 and RPWES2: weights to compute some southern pole values
!     (not used currently)
! RFDH(Y): contains the coefficient of vertical dependency.
!  (Y)= DV for divergence, VR for vorticity, T for temperature,
!  Q for humidity, O3 for thermodynamic ozon, SV for passive
!  scalars, SP for surface pressure.

! RSCR(X): differences of sines of latitudes divided by diffusion
!  coefficient.
!  (X) = "empty blank" for divergence, V for vorticity,
!  T for temperature, Q for humidity, O3 for thermodynamic ozon,
!  S for passive scalars.

! RF(X)AL: matrical elements
! (X) = D for divergence, V for vorticity, T for temperature,
!  Q for humidity, O3 for thermodynamic ozon, SV for passive
!  scalars.

! LFGPHD: orders if Fourier space horizontal diffusion has to be
!  called after inverse Legendre transforms or not.

! RFDAAM - lower matrix element for each KM
!   (Note: this matrix is diagonal with equal elements, so only one element 
!           is stored)

REAL(KIND=JPRB) :: RKDMN
REAL(KIND=JPRB) :: RKVMN
REAL(KIND=JPRB) :: RKTMN
REAL(KIND=JPRB) :: RKQMN
REAL(KIND=JPRB) :: RKO3MN
REAL(KIND=JPRB) :: RKSMN
REAL(KIND=JPRB) :: RFHDSP
REAL(KIND=JPRB) :: RPWEN1
REAL(KIND=JPRB) :: RPWEN2
REAL(KIND=JPRB) :: RPWES1
REAL(KIND=JPRB) :: RPWES2
REAL(KIND=JPRB),ALLOCATABLE:: RFHDVR(:)
REAL(KIND=JPRB),ALLOCATABLE:: RFHDDV(:)
REAL(KIND=JPRB),ALLOCATABLE:: RFHDT(:)
REAL(KIND=JPRB),ALLOCATABLE:: RFHDQ(:)
REAL(KIND=JPRB),ALLOCATABLE:: RFHDO3(:)
REAL(KIND=JPRB),ALLOCATABLE:: RFHDSV(:)
REAL(KIND=JPRB),ALLOCATABLE:: RSCR(:)
REAL(KIND=JPRB),ALLOCATABLE:: RSCRV(:)
REAL(KIND=JPRB),ALLOCATABLE:: RSCRT(:)
REAL(KIND=JPRB),ALLOCATABLE:: RSCRQ(:)
REAL(KIND=JPRB),ALLOCATABLE:: RSCRO3(:)
REAL(KIND=JPRB),ALLOCATABLE:: RSCRS(:)
REAL(KIND=JPRB),ALLOCATABLE:: RFDAAM(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: RFDAL(:,:,:,:)
REAL(KIND=JPRB),ALLOCATABLE:: RFVAL(:,:,:,:)
REAL(KIND=JPRB),ALLOCATABLE:: RFTAL(:,:,:,:)
REAL(KIND=JPRB),ALLOCATABLE:: RFQAL(:,:,:,:)
REAL(KIND=JPRB),ALLOCATABLE:: RFO3AL(:,:,:,:)
REAL(KIND=JPRB),ALLOCATABLE:: RFSAL(:,:,:,:)
LOGICAL :: LFGPHD

END MODULE YOMFHD
