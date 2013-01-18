MODULE YEMCT0

USE PARKIND1  ,ONLY : JPRB 

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Control variables for the job - constant within job

!========== ALADIN SWITCH   =========================
!  LEQLIMSAT : switch to call sueqlimsat in cnt3 in order to force
!              relative humidity between 0. and 100 %    
!  L_ZERO_EZONE : key to zero out forecast differences in the E-zone (ald/programs/bdiff.F90)
!  L_GPQ_BDIFF  : key to let to use YQ_NL%LGP=.TRUE. with LSPRT=.FALSE. when 
!               generating forecast differences 
!               (used in arp/setup/suctrl_gflattr.F90) i.e. in the AROME case 
!  LSMIXBC : spectrally mix bg field with first boundary file (canari)
!  ERESBC : grid resolution of boundary file before interpolation (in degrees)
!  VEXPLSMIX : exponent in vertical profile for LSMIXBC option

LOGICAL :: LEQLIMSAT

LOGICAL :: L_ZERO_EZONE
LOGICAL :: L_GPQ_BDIFF
LOGICAL :: LSMIXBC
REAL(KIND=JPRB) :: ERESBC
REAL(KIND=JPRB) :: VEXPLSMIX
!     ------------------------------------------------------------------
END MODULE YEMCT0
