SUBROUTINE ONEDVAR_FSTSCRN(KSENS_ID, K1D_Y, PTB_OBS, PSLAT_OBS, PSEA_ICE, &
  &  PLAND_SEA, PT_SFC, KID_DV)

! *ONEDVAR_FSTSCRN* - ONEDVAR FAST SCREENING CHECK

! PURPOSE.   INITIAL ONEDVAR SCREENING
! --------

! Called by ONEDVAR_SCREEN and ONEDVAR_RAINTB_SET

! AUTHOR.
! -------
! Chris O'Dell   *ECMWF*  17-Jan-2006

! MODIFICATIONS.
! --------------
! 15-Sept-2007    Alan Geer     Merged cloud screening tests with clear sky stream
! 09-Jan -2009    Alan Geer     Minor change to MW imager LWP regression function 
!                               interface      

USE PARKIND1  , ONLY: JPIM, JPRB
USE YOMHOOK   , ONLY: LHOOK, DR_HOOK
USE YOMONEDVAR, ONLY: RLIMIT_LAT_1DV, IFAIL_LATITUDE, IFAIL_TSFC_ICE, IFAIL_CLEAR, &
 & IFAIL_LAND, IFAIL_OBS_TB_BOUNDS

IMPLICIT NONE

! Input/Output Parameters
INTEGER(KIND=JPIM), INTENT(IN) :: KSENS_ID  ! The sensor ID number.  Eg, SSM/I=6, TMI=17.
INTEGER(KIND=JPIM), INTENT(IN) :: K1D_Y     ! Number of Channels for this sensor   
REAL(KIND=JPRB), INTENT(IN) :: PTB_OBS(K1D_Y) ! Observed TBs for one profile.   
REAL(KIND=JPRB), INTENT(IN) :: PSLAT_OBS    ! Sine of Latitude
REAL(KIND=JPRB), INTENT(IN) :: PSEA_ICE     ! Sea-ice fraction (0=No Sea Ice)
REAL(KIND=JPRB), INTENT(IN) :: PLAND_SEA    ! Land-sea fraction (1=Land)
REAL(KIND=JPRB), INTENT(IN) :: PT_SFC       ! Surface Temperature (Kelvin)
INTEGER(KIND=JPIM), INTENT(INOUT) :: KID_DV ! Failure code

! Local Variables
REAL(KIND=JPRB)    :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: I_CHAN
REAL(KIND=JPRB)    :: ZLWP
LOGICAL            :: LL_D37, LL_LWP

!* External functions
LOGICAL, EXTERNAL :: MWAVE_CLOUD

IF (LHOOK) CALL DR_HOOK('onedvar_fstscrn',0,ZHOOK_HANDLE)

! Latitude Test
IF (ABS (PSLAT_OBS) > RLIMIT_LAT_1DV) THEN
  KID_DV = IBSET(KID_DV, IFAIL_LATITUDE)     
  IF (LHOOK) CALL DR_HOOK('onedvar_fstscrn',1,ZHOOK_HANDLE)
  RETURN
ENDIF

IF (PLAND_SEA == 0.0_JPRB) THEN  

  ! Ocean points
  
  ! Sea-ice test
  IF (PSEA_ICE /=  0.0_JPRB) THEN 
    KID_DV = IBSET(KID_DV, IFAIL_TSFC_ICE)
  ENDIF

  ! Surface temperature test
  IF (PT_SFC < 275.0_JPRB) THEN 
    KID_DV = IBSET(KID_DV, IFAIL_TSFC_ICE)
  ENDIF

  ! LWP over-ocean test
  IF (.NOT. MWAVE_CLOUD(K1D_Y, PTB_OBS, 0.0_JPRB, KSENS_ID, ZLWP, LL_D37, LL_LWP, .FALSE.) ) THEN
    KID_DV = IBSET(KID_DV, IFAIL_CLEAR)
  ENDIF

ELSE
  
  ! Land point
  KID_DV = IBSET (KID_DV, IFAIL_LAND)

ENDIF

! Test observation TBs for out-of-bounds
DO I_CHAN = 1, K1D_Y
  IF (PTB_OBS(I_CHAN) < 50.0_JPRB .OR. PTB_OBS(I_CHAN) > 350.0_JPRB) THEN
    KID_DV  = IBSET (KID_DV, IFAIL_OBS_TB_BOUNDS)
    EXIT
  ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK('onedvar_fstscrn',1,ZHOOK_HANDLE)

END SUBROUTINE ONEDVAR_FSTSCRN

