FUNCTION MWAVE_LWP( K1D_Y, PTB_OBS, PZEN, KSENS_ID, LD_MWAVE, LD_SLANT)

! Estimate cloud liquid water path (over oceans only), based on a simple 
! regression using the 22v and 37v channels, or nearest equivalents, 
! on a microwave imager or sounder.

! The original form of this regression, and the parameters for SSMI, come 
! from Karstens, Simmer and Ruprecht (1994) in Meteorol. Atmos. Phys, 54, 
! p.157-171. 

! A revised functional form incorporating zenith angle dependence for use 
! with AMSU-A is described in Geer, "Assimilation of rain and cloud affected
! radiances at ECMWF", ECMWF/EUMETSAT fellowship programme 5th year report, 2011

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
! 20-Apr -2011  Alan Geer      Revised AMSU-A LWP formula 
! 21-Nove-2011  LF Meunier     Move AMSU-A/ATMS emissivity corr. in the YLCOEF structure
! 19-Nove-2014  C. Lupu        Updates to sensors and platform lists from rttov_consts

USE PARKIND1    , ONLY: JPIM, JPRB
USE YOMHOOK     , ONLY: LHOOK, DR_HOOK
USE YOMANCS     , ONLY: RMDI, RADIANS 
USE GET_LWPCOEFF_MIX , ONLY: YCOEFF, GET_LWPCOEFF 
USE RTTOV_CONST     , ONLY : INST_ID_AMSUA
 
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
REAL(KIND=JPRB) :: ZTB22V, ZTB37V, ZEMIS_CORRECT, ZCOSZEN

IF (LHOOK) CALL DR_HOOK('MWAVE_LWP',0,ZHOOK_HANDLE)

MWAVE_LWP = 0.0_JPRB
 
IF ( GET_LWPCOEFF(KSENS_ID, YLCOEFF, LD_MWAVE) ) THEN

  IF (YLCOEFF%ZAEMIS /= 0._JPRB .AND. YLCOEFF%ZBEMIS /= 0) THEN
    ZCOSZEN       = COS(RADIANS*PZEN)
    ZEMIS_CORRECT = ZCOSZEN*(YLCOEFF%ZAEMIS + YLCOEFF%ZBEMIS*ZCOSZEN)
  ELSE
    ZCOSZEN       = 1._JPRB
    ZEMIS_CORRECT = 0._JPRB
  ENDIF

  IF( PTB_OBS (YLCOEFF%I22V) /= RMDI .AND. PTB_OBS (YLCOEFF%I37V) /= RMDI ) THEN

    ZTB22V = PTB_OBS (YLCOEFF%I22V) + YLCOEFF%ZABIAS
    ZTB37V = PTB_OBS (YLCOEFF%I37V) + YLCOEFF%ZBBIAS

    IF (ZTB22V < YLCOEFF%ZTBCONST .AND. ZTB37V < YLCOEFF%ZTBCONST) THEN

      MWAVE_LWP = YLCOEFF%ZCONST - ZEMIS_CORRECT &
              & + YLCOEFF%ZA * LOG(YLCOEFF%ZTBCONST - ZTB22V) &
              & - YLCOEFF%ZB * LOG(YLCOEFF%ZTBCONST - ZTB37V)
      IF(.NOT.LD_SLANT) MWAVE_LWP = MWAVE_LWP * ZCOSZEN 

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
