MODULE YOMDYNDIFF

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!=========== VARIABLES FOR ECMWF DIFFUSION SETUP =========================!

! horizontal diffusion serves 4 purposes, 
! a) to compensate for actual viscosity (physics)
! b) to stop the build-up of energy/enstrophy at the smallest scales
! c) as a sponge at the top of the model
! d) to keep the TL and NL evolution similar 
! With LGRADSP=T (b) does not happen anymore, but there is still "physics" missing 
! (i.e. averaged fluctuations on the resolved grid) due to the closure problem. 
! We also still need the sponge layer to prevent unphysical reflections of vertically 
! propagating gravity waves from the model top.
! Given that (b) is solved by the LGRADSP=T filter, less strong (horizontal) diffusion may be applied 
! in the model integration.
! The switches LHDIFFM and NDIFFACT express the strength of horizontal diffusion as a multiple of the time-step.
! The switch LGPSTRESS=T (+tuning parameters RCLSTRESS, RCLPOLE) provide
! an alternative non-linear diffusion (together with spectral viscosity) to add physically based averaged
! fluctuations. For simplicity the sponge is left as tuned in the standard diffusion case.

! LGRADSP   : special switch for de-aliasing the pressure gradient term
! LHDIFFM   : if true, apply horizontal diffusion as a multiple of the time-step (outside sponge)
! NDIFFACT  : specifies the multiple of the time-step for horizontal diffusion (outside sponge)
! LGPSTRESS : switch for computing 2D stress tensor with dynamic similarity model (default==FALSE),
!             in this case spectral viscosity is used instead of horizontal diffusion (outside sponge)

! 1) default for model run: LGRADSP=T, LGPSTRESS=F, LHDIFFM=T, NDIFFACT=6-8
! 2) default for data assimilation: LGRADSP=T, LGPSTRESS=F, LHDIFFM=F

LOGICAL :: LGRADSP
LOGICAL :: LHDIFFM
INTEGER(KIND=JPIM) :: NDIFFACT
LOGICAL :: LGPSTRESS
REAL(KIND=JPRB) :: RCLSTRESS
REAL(KIND=JPRB) :: RCLPOLE
REAL(KIND=JPRB),ALLOCATABLE :: REFILV(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: REFILD(:,:)

! ----------------------------------------------------------------------
END MODULE YOMDYNDIFF
