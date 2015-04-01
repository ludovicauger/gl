MODULE GET_LWPCOEFF_MIX

! This module maintains a private table of radiative parameters for dealing
! with microwave imagers and sounders, and provides a function to return the 
! appropriate ones, given the satellite ID of a microwave imager. 

! The principal use of this module is in making a regression of liquid water 
! path, for which the parameters vary depending upon the instrument. See
! mwave_lwp.F90 for more information.

! Changes
! -------

! 15-Sept-2007  Alan Geer      Initial version
! 17-Sept-2008  Alan Geer      Use a different set of coeffs for all-sky 4D-Var
! 05-Febr-2009  Bill Bell      Add parameters for windsat.
! 10-Marc-2009  Qifeng Lu      add for FY3A MWRI
! 06-July-2010  Alan Geer      Included AMSU-A and changed module name
! 14-Octo-2010  Alan Geer      TMI and SSMIS retrievals re-derived  
! 20-Apri-2011  Alan Geer      Revised AMSU-A formula
! 21-Nove-2013  LF Meunier     Add ATMS + Emissivity Correction moved to YCOEFF
! 29- May-2014  Peter Lean     Add GMI
! 19-Nove-2014  C. Lupu        Updates to sensors and platform lists from rttov_consts

USE PARKIND1, ONLY: JPIM, JPRB

IMPLICIT NONE
SAVE

PRIVATE
PUBLIC  :: RDTB_LIMIT, YCOEFF, GET_LWPCOEFF

REAL(KIND=JPRB), PARAMETER :: RDTB_LIMIT = 40.0_JPRB  ! 37v-37h "rain" threshold

TYPE YCOEFF
  INTEGER (KIND=JPIM) :: I22V, I37V, I37H 
  REAL    (KIND=JPRB) :: ZCONST, ZA, ZB, ZLWP_LIMIT, ZABIAS, ZBBIAS, ZTBCONST
  ! Parameters for AMSU-A emissivity correction as a function of zenith angle:
  REAL    (KIND=JPRB) :: ZAEMIS, ZBEMIS
END TYPE YCOEFF

INTEGER(KIND=JPIM), PARAMETER :: NINST = 10

TYPE(YCOEFF) :: YMCOEFF(NINST)
TYPE(YCOEFF) :: YACOEFF(NINST)

!  -- Used for switching between rainy 1D+4D-Var or direct 4D-Var clear sky
!  -- (Windsat values are copies of AMSR-E parameters initially)
!
!  Index of channel 22v 37v 37h   CONST         A         B    LWP   A-BIAS-B  T_ATMOS AEMIS   BEMIS
DATA & 
& YMCOEFF(1) /YCOEFF( 3,  4,  5, 4.2993, 0.399635, 1.406920, 0.01,   0.0, 0.0, 280.0,   0.0,    0.0  )/, & ! SSMI
& YMCOEFF(2) /YCOEFF(14, 16, 15, 4.5367, 0.4768,   1.5442,   0.015, -1.8, 0.0, 280.0,   0.0,    0.0  )/, & ! SSMIS
& YMCOEFF(3) /YCOEFF( 5,  6,  7, 3.9291, 0.6112,   1.5461,   0.015,  1.8, 3.4, 280.0,   0.0,    0.0  )/, & ! TMI
& YMCOEFF(4) /YCOEFF( 7,  9, 10, 4.2405, 0.6027,   1.6150,   0.015,  0.2, 2.8, 280.0,   0.0,    0.0  )/, & ! AMSRE
& YMCOEFF(5) /YCOEFF( 5,  7,  8, 4.2405, 0.6027,   1.6150,   0.015,  0.2, 2.8, 280.0,   0.0,    0.0  )/, & ! MWRI
& YMCOEFF(6) /YCOEFF(11, 13, 14, 4.2405, 0.6027,   1.6150,   0.015,  0.2, 2.8, 280.0,   0.0,    0.0  )/, & ! Windsat
!  LFM: JPRB were added to be bit-reproducible compared to the previous implementation
!  Index of channel 22v 37v 37h        CONST            A              B     LWP    A-BIAS-B     T_ATMOS         AEMIS        BEMIS
& YMCOEFF(7) /YCOEFF( 1,  2,  2, 8.24_JPRB  , 0.754_JPRB ,   2.265_JPRB ,   0.07,   0.0, 0.0, 285.0_JPRB, &
& 2.622_JPRB, -1.846_JPRB)/, & ! AMSU-A  
& YMCOEFF(8) /YCOEFF( 1,  2,  2, 8.24_JPRB  , 0.754_JPRB ,   2.265_JPRB ,   0.07,   0.0, 0.0, 285.0_JPRB, &
& 2.622_JPRB, -1.846_JPRB)/, & ! ATMS
& YMCOEFF(9) /YCOEFF( 9, 11, 12, 4.2405, 0.6027,   1.6150,   0.015,  0.2, 2.8, 280.0, 0.0, 0.0 )/, & ! AMSR2
&YMCOEFF(10) /YCOEFF( 5,  6,  7, 4.2405, 0.6027,   1.6150,   0.015,  0.2, 2.8, 280.0, 0.0, 0.0 )/, & ! GMI

!  -- Used for diagnostics with all-sky 4D-Var 

!  SSMI and AMSR-E values have been derived using a new technique that avoids 
!  ad-hoc bias corrections, by A. Geer on 17-Sept-2008. The 0.05kg m-2 threshold
!  gives roughly half observations "clear" and half "cloudy".
!  TMI and SSMIS (F17) done on 14-Oct-2010.
!  Windsat parameters are a copy of the AMSR-E coefficients for initial implementation.
!
!  Index of channel 22v 37v 37h   CONST         A         B    LWP   A-BIAS-B  T_ATMOS AEMIS       BEMIS
& YACOEFF(1)/YCOEFF( 3,  4,  5, 4.0170, 0.3458,   1.2796,   0.05,   0.0, 0.0, 280.0,  0.0,         0.0       )/, & ! SSMI
& YACOEFF(2)/YCOEFF(14, 16, 15, 3.5894, 0.3665,   1.2068,   0.045,  0.0, 0.0, 280.0,  0.0,         0.0       )/, & ! SSMIS
& YACOEFF(3)/YCOEFF( 5,  6,  7, 3.2968, 0.4679,   1.2368,   0.055,  0.0, 0.0, 280.0,  0.0,         0.0       )/, & ! TMI
& YACOEFF(4)/YCOEFF( 7,  9, 10, 3.9250, 0.5354,   1.4569,   0.05,   0.0, 0.0, 280.0,  0.0,         0.0       )/, & ! AMSRE
& YACOEFF(5)/YCOEFF( 5,  7,  8, 3.9250, 0.5354,   1.4569,   0.05,   0.0, 0.0, 280.0,  0.0,         0.0       )/, & ! MWRI
& YACOEFF(6)/YCOEFF(11, 13, 14, 3.9250, 0.5354,   1.4569,   0.05,   0.0, 0.0, 280.0,  0.0,         0.0       )/, & ! Windsat
& YACOEFF(7)/YCOEFF( 1,  2,  2, 8.24  , 0.754 ,   2.265 ,   0.07,   0.0, 0.0, 285.0,  2.539_JPRB, -1.744_JPRB)/, & ! AMSU-A  
& YACOEFF(8)/YCOEFF( 1,  2,  2, 8.24  , 0.754 ,   2.265 ,   0.07,   0.0, 0.0, 285.0,  2.539_JPRB, -1.744_JPRB)/, & ! ATMS
& YACOEFF(9)/YCOEFF( 9, 11, 12, 3.9250, 0.5354,   1.4569,   0.05,   0.0, 0.0, 280.0,  0.0,         0.0       )/, & ! AMSR2
& YACOEFF(10)/YCOEFF( 5,  6,  7, 3.9250, 0.5354,   1.4569,   0.05,   0.0, 0.0, 280.0,  0.0,         0.0       )/    ! GMI
CONTAINS


! Function to return the appropriate coefficients and channel
! indices given a particular sensor ID. The return value of
! the function is TRUE if the sensor was recognised and FALSE
! if not.

FUNCTION GET_LWPCOEFF( KSENS_ID, YDCOEFF, LD_MWAVE)

  USE YOMHOOK, ONLY : LHOOK, DR_HOOK 
  USE RTTOV_CONST, ONLY : inst_id_ssmi, inst_id_ssmis, inst_id_amsre, inst_id_amsr2, inst_id_tmi, &
    &  inst_id_mwri, inst_id_windsat, inst_id_amsua, inst_id_atms, inst_id_gmi

  INTEGER(KIND=JPIM), INTENT(IN) :: KSENS_ID     ! I: Sensor ID
  TYPE(YCOEFF), INTENT(OUT)      :: YDCOEFF      ! O: Coefficients
  LOGICAL, INTENT(IN)            :: LD_MWAVE     ! I: Select "all-sky" coeffs
  LOGICAL                        :: GET_LWPCOEFF ! O: Success = TRUE

  INTEGER (KIND=JPIM) :: I
  REAL (KIND=JPRB)    :: ZHOOK_HANDLE  

  IF (LHOOK) CALL DR_HOOK('GET_LWPCOEFF_MIX:GET_LWPCOEFF',0,ZHOOK_HANDLE) 

  GET_LWPCOEFF = .TRUE. 

  SELECT CASE(KSENS_ID)

    CASE(inst_id_ssmi)  
      I=1
    CASE(inst_id_ssmis) 
      I=2
    CASE(inst_id_tmi)   
      I=3
    CASE(inst_id_amsre) 
      I=4
    CASE(inst_id_mwri) 
      I=5
    CASE(inst_id_windsat) 
      I=6
    CASE(inst_id_amsua) 
      I=7
    CASE(inst_id_atms) 
      I=8
    CASE(inst_id_amsr2) 
    CASE(inst_id_gmi) 
      I=9
    CASE DEFAULT
      GET_LWPCOEFF = .FALSE.

  END SELECT

  IF (GET_LWPCOEFF) THEN
    IF(LD_MWAVE) THEN
      YDCOEFF = YACOEFF(I)
    ELSE
      YDCOEFF = YMCOEFF(I)
    ENDIF
  ENDIF

  IF (LHOOK) CALL DR_HOOK('GET_LWPCOEFF_MIX:GET_LWPCOEFF',1,ZHOOK_HANDLE)

END FUNCTION GET_LWPCOEFF

END MODULE GET_LWPCOEFF_MIX
