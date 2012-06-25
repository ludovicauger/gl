FUNCTION MWAVE_LWP( K1D_Y, PTB_OBS, PZEN, KSENS_ID, LD_MWAVE, LD_SLANT)

! Estimate cloud liquid water path (over oceans only), based on a simple 
! regression using the 22v and 37v channels, or nearest equivalents, 
! on a microwave imager or sounder.

! The original form of this regression, and the parameters for SSMI, come 
! from Karstens, Simmer and Ruprecht (1994) in Meteorol. Atmos. Phys, 54, 
! p.157-171. 

! Fits for TMI, SSMIS, AMSR-E, and a revised functional form incorporating
! zenith angle dependence for use with AMSU-A are described in Geer,
! "Liquid water path regressions for microwave imagers and sounders",
! ECMWF/EUMETSAT fellowship report no. XX, 2010

! The now obsolete clear-sky parameters for TMI, SSMIS and AMSRE were fitted by
! Niels Bormann using RTTOV simulated radiances from first guess fields. 
! As a result of the relatively large biases between first guess and
! observations, observations need to be given an ad-hoc bias correction
! before they can be used in a regression that has been tuned using the 
! first guess. 

! Changes
! -------

! 15-Sept-2007  Alan Geer      Initial version
! 02-Sept-2008  Alan Geer      Add test for RMDI
! 17-Sept-2008  Alan Geer      Allow use of different coefficients with
!                              all-sky 4D-Var of mw imagers
! 06-July-2010  Alan Geer      Add AMSU-A capability and rename

USE PARKIND1    , ONLY: JPIM, JPRB
USE YOMHOOK     , ONLY: LHOOK, DR_HOOK
USE YOMANCS     , ONLY: RMDI, RADIANS 
USE GET_LWPCOEFF_MIX , ONLY: RTBCONST, YCOEFF, REMIS_AMSUA_24, REMIS_AMSUA_31, GET_LWPCOEFF 
USE YOMTVRAD    , ONLY : MSENSOR_AMSUA
 
IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KSENS_ID ! The sensor ID number (SSMI=6 TMI=17 etc.)
INTEGER(KIND=JPIM), INTENT(IN) :: K1D_Y    ! Number of channels
REAL(KIND=JPRB),    INTENT(IN) :: PTB_OBS(K1D_Y) ! TB obs for a single profile. [K]
REAL(KIND=JPRB),    INTENT(IN) :: PZEN     ! Zenith angle. [degrees]
LOGICAL,            INTENT(IN) :: LD_MWAVE ! Flag to select mwave-specific coeffs
LOGICAL,            INTENT(IN) :: LD_SLANT ! false=vertical column LWP; true = slant path
REAL(KIND=JPRB)                :: MWAVE_LWP   ! Liquid water path [kg m^-2]

TYPE(YCOEFF)    :: YLCOEFF
REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZTB22V, ZTB37V, ZEMIS_CORRECT(2), ZSECZEN

IF (LHOOK) CALL DR_HOOK('MWAVE_LWP',0,ZHOOK_HANDLE)

MWAVE_LWP = 0.0_JPRB
 
IF ( GET_LWPCOEFF(KSENS_ID, YLCOEFF, LD_MWAVE) ) THEN

  IF( KSENS_ID == MSENSOR_AMSUA ) THEN
    ZSECZEN          = 1.0_JPRB/COS(RADIANS*PZEN)
    ZEMIS_CORRECT(1) = REMIS_AMSUA_24(1)*EXP(REMIS_AMSUA_24(2)*ZSECZEN)
    ZEMIS_CORRECT(2) = REMIS_AMSUA_31(1)*EXP(REMIS_AMSUA_31(2)*ZSECZEN)
  ELSE
    ZSECZEN            = 1.0_JPRB
    ZEMIS_CORRECT(1:2) = 0.0_JPRB
  ENDIF

  IF( PTB_OBS (YLCOEFF%I22V) /= RMDI .AND. PTB_OBS (YLCOEFF%I37V) /= RMDI ) THEN

    ZTB22V = PTB_OBS (YLCOEFF%I22V) + YLCOEFF%ZABIAS
    ZTB37V = PTB_OBS (YLCOEFF%I37V) + YLCOEFF%ZBBIAS

    IF (ZTB22V < RTBCONST .AND. ZTB37V < RTBCONST) THEN

      MWAVE_LWP = YLCOEFF%ZCONST + &
        & YLCOEFF%ZA * (LOG(RTBCONST - ZTB22V) - ZEMIS_CORRECT(1)) - &
        & YLCOEFF%ZB * (LOG(RTBCONST - ZTB37V) - ZEMIS_CORRECT(2)) 
      IF(.NOT.LD_SLANT) MWAVE_LWP = MWAVE_LWP / ZSECZEN 

    ELSE

      ! Regression will fail given excessively high Tb. This might
      ! still indicate cloud or rain, however.
      MWAVE_LWP = RMDI

    ENDIF
  ELSE
    MWAVE_LWP = RMDI
  ENDIF
ELSE
  
  CALL ABOR1(' MWAVE_LWP: Unknown instrument') 

ENDIF

IF (LHOOK) CALL DR_HOOK('MWAVE_LWP',1,ZHOOK_HANDLE)

END FUNCTION MWAVE_LWP
