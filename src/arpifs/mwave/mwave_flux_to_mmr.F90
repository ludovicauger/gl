SUBROUTINE MWAVE_FLUX_TO_MMR ( &
 & KLEV,      & ! in:  dimensions   
 & ksat,      & ! in:  satellite ID (for mwave) 
 & ldrain,    & ! in:  true: this is rain; false: this is snow
 & pflux_fw,  & ! in:  hydrometeor flux profile [kg/m2/s]
 & pcont_fw,  & ! out: density [kg/m3] or mmr [kg/kg]
 & ppres_fw,  & ! in:  pressure (mmr only)
 & ptemp_fw,  & ! in:  temperature (mmr only)
 & pflux_tl,  & ! in:  hydrometeor flux profile [kg/m2/s]
 & pcont_tl,  & ! out: density [kg/m3] or mmr [kg/kg]
 & ppres_tl,  & ! in:  pressure (mmr only)
 & ptemp_tl,  & ! in:  temperature (mmr only)
 & pflux_ad,  & ! out: hydrometeor flux profile [kg/m2/s]
 & pcont_ad,  & ! inout: density [kg/m3] or mmr [kg/kg]
 & ppres_ad,  & ! out: pressure (mmr only)
 & ptemp_ad,  & ! out: temperature (mmr only)
 & ldensity)    ! in:  true: density output; false or not present: mmr output

!**** 4D-Var in clouds/precipitation for microwave radiances 

!     Convert hydrometeor flux to density or mass mixing ratio

!     Modifications:
!     12-Dec-2012    Alan Geer  First version

!**** MODULES      

!* KIND     
USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK

!* IFS
USE YOMCST  , ONLY: RD

IMPLICIT NONE
          
!* Common variables
INTEGER (KIND=JPIM),        INTENT (IN)  :: KLEV, KSAT
LOGICAL,                    INTENT (IN)  :: LDRAIN
REAL (KIND=JPRB),           INTENT (IN)  :: PFLUX_FW(KLEV)
REAL (KIND=JPRB),           INTENT (OUT) :: PCONT_FW(KLEV)
REAL (KIND=JPRB), OPTIONAL, INTENT (IN)  :: PPRES_FW(KLEV)
REAL (KIND=JPRB), OPTIONAL, INTENT (IN)  :: PTEMP_FW(KLEV)
REAL (KIND=JPRB), OPTIONAL, INTENT (IN)  :: PFLUX_TL(KLEV)
REAL (KIND=JPRB), OPTIONAL, INTENT (OUT) :: PCONT_TL(KLEV)
REAL (KIND=JPRB), OPTIONAL, INTENT (IN)  :: PPRES_TL(KLEV)
REAL (KIND=JPRB), OPTIONAL, INTENT (IN)  :: PTEMP_TL(KLEV)
REAL (KIND=JPRB), OPTIONAL, INTENT (INOUT) :: PFLUX_AD(KLEV)
REAL (KIND=JPRB), OPTIONAL, INTENT (INOUT) :: PCONT_AD(KLEV)
REAL (KIND=JPRB), OPTIONAL, INTENT (INOUT) :: PPRES_AD(KLEV)
REAL (KIND=JPRB), OPTIONAL, INTENT (INOUT) :: PTEMP_AD(KLEV)
LOGICAL, OPTIONAL, INTENT(IN) :: LDENSITY

REAL (KIND=JPRB) :: ZCONV_RAIN (2), ZCONV_SNOW (2), ZCONV (2)
REAL (KIND=JPRB) :: ZDE2MR_FW(KLEV), ZDE2MR_TL(KLEV), ZDE2MR_AD(KLEV), ZDENS_FW(KLEV)
REAL (KIND=JPRB), PARAMETER :: ZEM3 = 0.001_JPRB
LOGICAL :: LLTL, LLAD, LLMMR

! adjustment variables
REAL (KIND=JPRB) :: ZHOOK_HANDLE

#include "mwave_share_rtcoeff.intfb.h"

IF (LHOOK) CALL DR_HOOK ('MWAVE_FLUX_TO_MMR',0,ZHOOK_HANDLE)

! Decide if TL or AD behaviour
LLTL = PRESENT(PFLUX_TL) .AND. PRESENT(PCONT_TL)
LLAD = PRESENT(PFLUX_AD) .AND. PRESENT(PCONT_AD)

! Decide if mmr (default) or density output
LLMMR = .TRUE.
IF (PRESENT(LDENSITY)) LLMMR = .NOT.LDENSITY

CALL MWAVE_SHARE_RTCOEFF (ZCONV_RAIN, ZCONV_SNOW, KSAT) 
IF (LDRAIN) THEN
  ZCONV = ZCONV_RAIN
ELSE
  ZCONV = ZCONV_SNOW
ENDIF

! Convert from flux [kg/m2/s] to density [kg/m3] using old RTTOV-SCATT 
! fall speed and size distribution assumptions 
PCONT_FW           = 0.0_JPRB
IF (LLTL) PCONT_TL = 0.0_JPRB

WHERE (PFLUX_FW > 0.0_JPRB) &
  & PCONT_FW = ZEM3 * ((PFLUX_FW * ZCONV (1)) ** ZCONV (2))
IF (LLTL) WHERE (PFLUX_FW > 0.0_JPRB) &
  & PCONT_TL = ZEM3 * ((PFLUX_FW * ZCONV (1)) ** (ZCONV (2) - 1.0_JPRB)) &
  &          * ZCONV (1) * ZCONV (2) * PFLUX_TL  

IF (LLMMR) THEN
 
  ! Save for adjoint and tl
  IF(LLTL .OR. LLAD) ZDENS_FW = PCONT_FW

  ! Convert density to mixing ratio [kg/kg] 
  ZDE2MR_FW  = RD * PTEMP_FW / PPRES_FW
  PCONT_FW   = PCONT_FW * ZDE2MR_FW
  IF (LLTL) THEN
    ZDE2MR_TL = RD / PPRES_FW * PTEMP_TL - RD * PTEMP_FW / (PPRES_FW**2) * PPRES_TL
    PCONT_TL  = ZDENS_FW * ZDE2MR_TL + PCONT_TL * ZDE2MR_FW
  ENDIF

ENDIF

! Adjoint part
IF (LLAD) THEN

  IF (LLMMR) THEN
    ! Convert density to mixing ratio [kg/kg] 
    ZDE2MR_AD = ZDENS_FW * PCONT_AD 
    PCONT_AD  = PCONT_AD * ZDE2MR_FW
    PTEMP_AD  = PTEMP_AD + RD / PPRES_FW * ZDE2MR_AD
    PPRES_AD  = PPRES_AD - RD * PTEMP_FW / (PPRES_FW**2) * ZDE2MR_AD
    ZDE2MR_AD = 0.0_JPRB
  ENDIF

  ! Convert from flux [kg/m2/s] to density [kg/m3]
  WHERE (PFLUX_FW > 0.0_JPRB) 
    PFLUX_AD  = PFLUX_AD + &
      & PCONT_AD * ZEM3 * ZCONV (1) * ZCONV (2) * &
      & ((PFLUX_FW * ZCONV (1)) ** (ZCONV (2) - 1.0_JPRB)) 
  ENDWHERE
  PCONT_AD = 0.0_JPRB

ENDIF
            
IF (LHOOK) CALL DR_HOOK ('MWAVE_FLUX_TO_MMR',1,ZHOOK_HANDLE) 

END SUBROUTINE MWAVE_FLUX_TO_MMR
