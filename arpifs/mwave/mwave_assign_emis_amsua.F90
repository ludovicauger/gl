SUBROUTINE MWAVE_ASSIGN_EMIS_AMSUA ( KSAT, KCHAN, LDSEAICE, PEMIS_MIN, PDEMIS, KMAP)

!**** Emissivity assignments for AMSUA over land and sea-ice 

!     P. Weston   ECMWF    Jun 2016

!     Modifications:

!**** MODULES      

!* KIND     
USE PARKIND1,   ONLY: JPIM, JPRB
USE YOMHOOK ,   ONLY: LHOOK, DR_HOOK

USE YOMMWAVE, ONLY: MWAVE_ID

IMPLICIT NONE

INTEGER (KIND=JPIM),    INTENT (IN)    :: KSAT, KCHAN ! Satellite number in mwave_id; number of channels
LOGICAL,                INTENT (IN)    :: LDSEAICE    ! Sea ice (true) or land (false)
REAL (KIND=JPRB),       INTENT (OUT)   :: PEMIS_MIN(KCHAN) ! Minimum acceptable emissivity retrieval   
REAL (KIND=JPRB),       INTENT (OUT)   :: PDEMIS(KCHAN) ! Maximum acceptable emissivity difference in atlas/retrieval mode
INTEGER(KIND=JPIM),     INTENT (OUT)   :: KMAP(KCHAN) ! Channel to supply emissivity retrieval 

INTEGER (KIND=JPIM) :: I50V
REAL (KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('MWAVE_ASSIGN_EMIS_AMSUA',0,ZHOOK_HANDLE)

I50V  = MWAVE_ID(KSAT)%I50V

KMAP(:)    = -1
PDEMIS(:) = 0.06_JPRB ! consistent with SSMIS temperature sounding channels
PEMIS_MIN(:) = 0.55_JPRB

! Channels 1-15 use channel 3 retrieved emissivity
KMAP(1:15)=I50V

IF (LHOOK) CALL DR_HOOK('MWAVE_ASSIGN_EMIS_AMSUA',1,ZHOOK_HANDLE)

END SUBROUTINE MWAVE_ASSIGN_EMIS_AMSUA
