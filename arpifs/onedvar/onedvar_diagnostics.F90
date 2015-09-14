!**** 1D-Var in clouds/precipitation for SSM/I radiances

! Provides diagnostic output for archiving in the ODB, 
! including the calculation of total column integrals 
! (in kg m^-2) of cloud and rain-related parameters.

! A. Geer    16-Feb-2007     First implementation

SUBROUTINE ONEDVAR_DIAGNOSTICS(YDDIMV, &
 & KSTART, KEND,&! in: start and end points in grid point array 
 & KPROMA,&! in: no of grid pts.
 & P_SFC,&! in: pressure @ sfc
 & PT,&! in: temperature
 & PQ,&! in: spec. humidity
 & PRR,&! in: rain
 & PRS,&! in: snow
 & PRL,&! in: cloud water
 & PRI,&! in: cloud ice
 & PTCWV,&! out: total column water vapour
 & PRWP,&! out: rain water path
 & PSWP,&! out: snow water path
 & PCWP,&! out: cloud water path
 & PIWP,&! out: cloud ice water path
 & PRR_SFC,&! out: surface rain rate
 & PRS_SFC)   ! out: surface snow rate)
 
! Module constants
! O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
USE YOMDIMV     , ONLY : TDIMV
USE YOMCST       , ONLY: RG, RD
USE PARKIND1     , ONLY: JPRB, JPIM
USE YOMVERT      , ONLY: YRVAB
USE YOMHOOK      , ONLY: LHOOK, DR_HOOK

IMPLICIT NONE

! Interface
TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
INTEGER (KIND=JPIM), INTENT (IN) :: KSTART, KEND, KPROMA

REAL (KIND=JPRB), INTENT (IN), DIMENSION (KPROMA) :: P_SFC

REAL (KIND=JPRB), INTENT (IN), DIMENSION (KPROMA, YDDIMV%NFLEVG) ::&
  & PT, PQ, PRR, PRS, PRL, PRI

REAL (KIND=JPRB), INTENT (OUT), DIMENSION (KPROMA) ::&
  & PTCWV, PRWP, PSWP, PCWP, PIWP, PRR_SFC, PRS_SFC

! Local variables
REAL (KIND=JPRB), DIMENSION (YDDIMV%NFLEVG+1) :: ZPH
REAL (KIND=JPRB), DIMENSION (YDDIMV%NFLEVG) :: ZDP, ZDLNP, ZDZ, ZRHOAIR_RAIN, ZRHOAIR_SNOW
INTEGER (KIND=JPIM) :: I_PROF, I_LEV
REAL (KIND=JPRB) :: ZHOOK_HANDLE
REAL (KIND=JPRB) :: ZRHO_RAIN, ZRHO_SNOW, ZCONV_RAIN(2), ZCONV_SP(2) 

IF (LHOOK) CALL DR_HOOK ('ONEDVAR_DIAGNOSTICS',0,ZHOOK_HANDLE)

! Get coefficients used within RTTOV to covert rain fluxes to
! densities
CALL ONEDVAR_RAIN_COEFFS (ZRHO_RAIN, ZRHO_SNOW, ZCONV_RAIN, ZCONV_SP) 

DO I_PROF = KSTART, KEND

  ! Calculate half level pressures
  ZPH(1:YDDIMV%NFLEVG+1) = YRVAB%VBH (0:YDDIMV%NFLEVG) * P_SFC(I_PROF) + YRVAB%VAH (0:YDDIMV%NFLEVG)

  ! Calculate full level pressure width, and logarithmic pressure ratio
  DO I_LEV = 1, YDDIMV%NFLEVG
    ZDP (I_LEV) = ZPH(I_LEV+1) - ZPH(I_LEV)
  ENDDO 

  ! Calculate logarithmic pressure ratio; at TOA set it to 0 as this
  ! ratio would otherwise be infinite with a model top pressure of 0
  ZDLNP(1) = 0.0_JPRB
  DO I_LEV = 2, YDDIMV%NFLEVG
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
  PRR_SFC(I_PROF) = PRR(I_PROF,YDDIMV%NFLEVG)
  PRS_SFC(I_PROF) = PRS(I_PROF,YDDIMV%NFLEVG)

ENDDO

IF (LHOOK) CALL DR_HOOK('ONEDVAR_DIAGNOSTICS',1,ZHOOK_HANDLE)
END SUBROUTINE ONEDVAR_DIAGNOSTICS



