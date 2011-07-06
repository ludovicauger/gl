MODULE YEMCT0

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

LOGICAL :: LEQLIMSAT

LOGICAL :: L_ZERO_EZONE
LOGICAL :: L_GPQ_BDIFF
!     ------------------------------------------------------------------
END MODULE YEMCT0
