SUBROUTINE MWAVE_ASSIGN_EMIS_MHS ( KSAT, KCHAN, LDSNOWICE, PEMIS_MIN, PDEMIS, KMAP)

!**** Emissivity assignments for MHS over land and sea-ice 

!* Note slight differences in "i91h" etc. to actual MHS spec (e.g. 89v) 

!     A. Geer   ECMWF    Jan 2014

!     Modifications:
!     06-Oct-2014    Alan Geer    Extend to possible snow situations

!**** MODULES      

!* KIND     
USE PARKIND1,   ONLY: JPIM, JPRB
USE YOMHOOK ,   ONLY: LHOOK, DR_HOOK

USE YOMMWAVE, ONLY: MWAVE_ID

IMPLICIT NONE

INTEGER (KIND=JPIM),    INTENT (IN)    :: KSAT, KCHAN ! Satellite number in mwave_id; number of channels
LOGICAL,                INTENT (IN)    :: LDSNOWICE    ! Possible snow or sea ice (true) or land (false)
REAL (KIND=JPRB),       INTENT (OUT)   :: PEMIS_MIN(KCHAN) ! Minimum acceptable emissivity retrieval   
REAL (KIND=JPRB),       INTENT (OUT)   :: PDEMIS(KCHAN) ! Maximum acceptable emissivity difference in atlas/retrieval mode
INTEGER(KIND=JPIM),     INTENT (OUT)   :: KMAP(KCHAN) ! Channel to supply emissivity retrieval 

INTEGER (KIND=JPIM) :: I91H, I150H
REAL (KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('MWAVE_ASSIGN_EMIS_MHS',0,ZHOOK_HANDLE)

I91H  = MWAVE_ID(KSAT)%I91H
I150H = MWAVE_ID(KSAT)%I150H

KMAP(:)    = -1
PDEMIS(:) = 0.07_JPRB
PEMIS_MIN(:) = 0.55_JPRB

IF (.NOT. LDSNOWICE) THEN

  ! Land surfaces
  KMAP(MWAVE_ID(KSAT)%I150H)   = I91H
  KMAP(MWAVE_ID(KSAT)%I183PM7) = I91H
  KMAP(MWAVE_ID(KSAT)%I183PM3) = I91H
  KMAP(MWAVE_ID(KSAT)%I183PM1) = I91H

ELSE

  ! Possible snow or sea-ice
  PEMIS_MIN(I150H) = 0.65_JPRB
  KMAP(MWAVE_ID(KSAT)%I150H)   = I91H
  KMAP(MWAVE_ID(KSAT)%I183PM7) = I150H
  KMAP(MWAVE_ID(KSAT)%I183PM3) = I150H
  KMAP(MWAVE_ID(KSAT)%I183PM1) = I150H

ENDIF

IF (LHOOK) CALL DR_HOOK('MWAVE_ASSIGN_EMIS_MHS',1,ZHOOK_HANDLE)

END SUBROUTINE MWAVE_ASSIGN_EMIS_MHS
