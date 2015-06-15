!**** 1D-Var in clouds/precipitation for SSM/I radiances

! Provides diagnostic output for archiving in the ODB, 
! including the calculation of total column integrals 
! (in kg m^-2) of cloud and rain-related parameters.

! A. Geer    16-Feb-2007     First implementation

SUBROUTINE ONEDVAR_DIAGNOSTICS ( &  
 & KSTART, KEND, & ! in: start and end points in grid point array 
 & kproma, &  ! in: no of grid pts.
 & p_sfc, &   ! in: pressure @ sfc
 & pt, &      ! in: temperature
 & pq, &      ! in: spec. humidity
 & prr, &     ! in: rain
 & prs, &     ! in: snow
 & prl, &     ! in: cloud water
 & pri, &     ! in: cloud ice
 & ptcwv, &   ! out: total column water vapour
 & prwp, &    ! out: rain water path
 & pswp, &    ! out: snow water path
 & pcwp, &    ! out: cloud water path
 & piwp, &    ! out: cloud ice water path
 & prr_sfc, & ! out: surface rain rate
 & prs_sfc)   ! out: surface snow rate     
 
! Module constants
USE YOMDIMV      , ONLY: YRDIMV
USE YOMCST       , ONLY: RG, RD
USE PARKIND1     , ONLY: JPRB, JPIM
USE YOMVERT      , ONLY: YRVAB
USE YOMHOOK      , ONLY: LHOOK, DR_HOOK

IMPLICIT NONE

! Interface
INTEGER (KIND=JPIM), INTENT (IN) :: KSTART, KEND, KPROMA

REAL (KIND=JPRB), INTENT (IN), DIMENSION (KPROMA) :: P_SFC

REAL (KIND=JPRB), INTENT (IN), DIMENSION (KPROMA, YRDIMV%NFLEVG) ::  &  
  & PT, PQ, PRR, PRS, PRL, PRI

REAL (KIND=JPRB), INTENT (OUT), DIMENSION (KPROMA) ::  &  
  & PTCWV, PRWP, PSWP, PCWP, PIWP, PRR_SFC, PRS_SFC

! Local variables
REAL (KIND=JPRB), DIMENSION (YRDIMV%NFLEVG+1) :: ZPH
REAL (KIND=JPRB), DIMENSION (YRDIMV%NFLEVG) :: ZDP, ZDLNP, ZDZ, ZRHOAIR_RAIN, ZRHOAIR_SNOW
INTEGER (KIND=JPIM) :: I_PROF, I_LEV
REAL (KIND=JPRB) :: ZHOOK_HANDLE
REAL (KIND=JPRB) :: ZRHO_RAIN, ZRHO_SNOW, ZCONV_RAIN(2), ZCONV_SP(2) 

IF (LHOOK) CALL DR_HOOK ('ONEDVAR_DIAGNOSTICS',0,ZHOOK_HANDLE)

! Get coefficients used within RTTOV to covert rain fluxes to
! densities
CALL ONEDVAR_RAIN_COEFFS (ZRHO_RAIN, ZRHO_SNOW, ZCONV_RAIN, ZCONV_SP) 

DO I_PROF = KSTART, KEND

  ! Calculate half level pressures
  ZPH(1:YRDIMV%NFLEVG+1) = YRVAB%VBH (0:YRDIMV%NFLEVG) * P_SFC(I_PROF) + YRVAB%VAH (0:YRDIMV%NFLEVG)

  ! Calculate full level pressure width, and logarithmic pressure ratio
  DO I_LEV = 1, YRDIMV%NFLEVG
    ZDP (I_LEV) = ZPH(I_LEV+1) - ZPH(I_LEV)
  ENDDO 

  ! Calculate logarithmic pressure ratio; at TOA set it to 0 as this
  ! ratio would otherwise be infinite with a model top pressure of 0
  ZDLNP(1) = 0.0_JPRB
  DO I_LEV = 2, YRDIMV%NFLEVG
    ZDLNP (I_LEV) = LOG(ZPH(I_LEV+1) / ZPH(I_LEV))
  ENDDO 

  ! Column integrated specific humidity, cloud water and ice
  PTCWV(I_PROF) = SUM(PQ(I_PROF,:)  * ZDP / RG) 
  PCWP(I_PROF)  = SUM(PRL(I_PROF,:) * ZDP / RG) 
  PIWP(I_PROF)  = SUM(PRI(I_PROF,:) * ZDP / RG) 

  ! Calculate rain and snow densities from fluxes, using same 
  ! assumptions and relationship as used in the RTTOV scattering 
  ! r/t operator. This relationship is not given in SI units. The
  ! other constants here convert fluxes from kg m^-2 s^-1 to 
  ! mm hr^-1, then densities back from g m^-3 to kg m^-3
  ZRHOAIR_RAIN = 0.0_JPRB
  WHERE(PRR(I_PROF,:) > 0.0_JPRB) ZRHOAIR_RAIN = ( &
    & (ZCONV_RAIN(1) * 3600.0_JPRB * PRR(I_PROF,:) / ZRHO_RAIN ) ** &
    & ZCONV_RAIN(2) ) / 1000.0_JPRB   
  ZRHOAIR_SNOW = 0.0_JPRB
  WHERE(PRS(I_PROF,:) > 0.0_JPRB) ZRHOAIR_SNOW = ( &
    & ( ZCONV_SP(1) * 3600.0_JPRB * PRS(I_PROF,:) / ZRHO_SNOW ) ** &
    & ZCONV_SP(2) ) / 1000.0_JPRB   

  ! Layer thickness ignoring any dependence on q
  ZDZ = PT(I_PROF,:) * ZDLNP(:) * RD / RG 

  ! Column integrated rain and snow water paths
  PRWP(I_PROF) = SUM(ZDZ * ZRHOAIR_RAIN)
  PSWP(I_PROF) = SUM(ZDZ * ZRHOAIR_SNOW)

  ! Surface rainfall is the rainfall in the lowest full model level.
  ! (Note: although the physics works with rain fluxes on half levels,
  ! onedvar works with full level averages instead)
  PRR_SFC(I_PROF) = PRR(I_PROF,YRDIMV%NFLEVG)
  PRS_SFC(I_PROF) = PRS(I_PROF,YRDIMV%NFLEVG)

ENDDO

IF (LHOOK) CALL DR_HOOK('ONEDVAR_DIAGNOSTICS',1,ZHOOK_HANDLE)
END SUBROUTINE ONEDVAR_DIAGNOSTICS



