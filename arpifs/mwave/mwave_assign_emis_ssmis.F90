SUBROUTINE MWAVE_ASSIGN_EMIS_SSMIS (KSAT, KCHAN, LDSNOWICE, PEMIS_MIN, PDEMIS, KMAP)

!**** Assign emissivity over land for SSMI/S channels

!                    F.Baordo  

!     Modifications:
!     09-Aug-2013    Alan Geer    Allow multiple sensors, e.g. MHS
!     18-Feb-2014    Alan Geer    Emissivity assignment made more generic
!     07-Oct-2014    Alan Geer    Expand to all SSMIS, including F16 which at 50GHz is a pain
!     06-Oct-2014    Alan Geer    Extend to possible snow situations

!**** MODULES      

!* KIND     
USE PARKIND1,   ONLY: JPIM, JPRB
USE YOMHOOK ,   ONLY: LHOOK, DR_HOOK

!* IFS
USE YOMMWAVE,   ONLY: MWAVE_ID

IMPLICIT NONE
          
!* Common variables
INTEGER (KIND=JPIM),    INTENT (IN)    :: KSAT, KCHAN ! Satellite number in mwave_id; number of channels
LOGICAL,                INTENT (IN)    :: LDSNOWICE   ! Possible Sea ice / snow (true) or land (false)
REAL (KIND=JPRB),       INTENT (OUT)   :: PEMIS_MIN(KCHAN) ! Minimum acceptable emissivity retrieval   
REAL (KIND=JPRB),       INTENT (OUT)   :: PDEMIS(KCHAN) ! Maximum acceptable emissivity difference in atlas/retrieval mode
INTEGER(KIND=JPIM),     INTENT (OUT)   :: KMAP(KCHAN) ! Channel to supply emissivity retrieval 

INTEGER (KIND=JPIM) :: I50H, I50V, I150H, I183PM7, I183PM3, I183PM1,             &
                    & I19H, I19V, I22V, I37H, I37V, I91V, I91H

! adjustment variables
REAL (KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK ('MWAVE_ASSIGN_EMIS_SSMIS',0,ZHOOK_HANDLE)

! For readability, put these indices into local variables
I50V    = MWAVE_ID(KSAT)%I50V
I50H    = MWAVE_ID(KSAT)%I50H
I150H   = MWAVE_ID(KSAT)%I150H
I183PM7 = MWAVE_ID(KSAT)%I183PM7
I183PM3 = MWAVE_ID(KSAT)%I183PM3
I183PM1 = MWAVE_ID(KSAT)%I183PM1
I19H    = MWAVE_ID(KSAT)%I19H
I19V    = MWAVE_ID(KSAT)%I19V
I22V    = MWAVE_ID(KSAT)%I22V
I37H    = MWAVE_ID(KSAT)%I37H
I37V    = MWAVE_ID(KSAT)%I37V
I91V    = MWAVE_ID(KSAT)%I91V
I91H    = MWAVE_ID(KSAT)%I91H

! EMIS RET LIMIT TO AVOID CLOUD CONTAMINATION
! EMIS RET threshold in case emis ret is the only source available

! Defaults
PDEMIS(:) = 0.09_JPRB
PEMIS_MIN(:) = 0.55_JPRB 
KMAP(:) = -1

! Refined
PDEMIS(I19H) = 0.04_JPRB ! CHOOSE BETWEEN EMIS RET AND EMIS ATLAS according to ABS(EMISRET - EMISATLAS)
PDEMIS(I19V) = 0.03_JPRB  
PDEMIS(I37H) = 0.04_JPRB  
PDEMIS(I37V) = 0.03_JPRB  
IF (I50H /= -1) THEN 
  PDEMIS(I50H) = 0.06_JPRB  
ELSE
  ! F-16
  PDEMIS(I50V) = 0.06_JPRB  
ENDIF
PDEMIS(I91H) = 0.09_JPRB 
PDEMIS(I91V) = 0.07_JPRB 

IF (LDSNOWICE) THEN

  ! possible sea-ice or snow
  PEMIS_MIN(I150H) = 0.65_JPRB
  KMAP(I183PM7) = I150H
  KMAP(I183PM3) = I150H
  KMAP(I183PM1) = I150H

ELSE

  ! land
  KMAP(I183PM7) = I91H
  KMAP(I183PM3) = I91H
  KMAP(I183PM1) = I91H

ENDIF

KMAP(I150H)    = I91H
IF (I50H /= -1) THEN
  ! F-17 onwards have the intended polarisation 
  KMAP(2:7)      = I50H    ! temperature soundings (2-7)
  KMAP(19:KCHAN) = I50H ! upper atmospheric channels (19-24)
ELSE
  ! F16 is unique in having v-pol, not h-pol at 50 GHz
  KMAP(2:7)      = I50V
  KMAP(19:KCHAN) = I50V 
ENDIF
KMAP(I91H)     = I37H
KMAP(I91V)     = I37V
KMAP(I37H)     = I19H
KMAP(I37V)     = I19V
KMAP(I22V)     = I19V

IF (LHOOK) CALL DR_HOOK ('MWAVE_ASSIGN_EMIS_SSMIS',1,ZHOOK_HANDLE) 

END SUBROUTINE MWAVE_ASSIGN_EMIS_SSMIS
