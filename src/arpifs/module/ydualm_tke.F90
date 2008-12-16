MODULE YDUALM_TKE 

USE PARKIND1,  ONLY : JPRB

IMPLICIT NONE

SAVE

LOGICAL ,        PARAMETER :: LRESET  = .FALSE.  ! Set massflux and diffusion coefficients to zero
LOGICAL ,        PARAMETER :: EN_CASC = .TRUE.   ! Include energy cascade
REAL(KIND=JPRB), PARAMETER :: ZTAUEPS_FAC = 0.5  ! Proportionality factor for ZTAUEPS = ZTAUEPS_FAC * ZI / WSTAR
! ZTAUEPS_FAC = 0.5 gives ZTAUEPS = 400 secs for rico 
REAL(KIND=JPRB), ALLOCATABLE ::  CCSTAT(:,:)

END MODULE YDUALM_TKE
