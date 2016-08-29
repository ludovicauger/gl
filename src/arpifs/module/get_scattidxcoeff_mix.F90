MODULE GET_SCATTIDXCOEFF_MIX

! This module contains the information needed to compute scattering index
! for microwave instruments

! This is used in mw_clearsky_screen.F90

! Changes
! -------

! 21-Nove-2013  LF Meunier     Initial version (based on get_lwpcoeff_mix)
! 19-Nove-2014  C. Lupu        Updates to sensors and platform lists from rttov_consts

USE PARKIND1, ONLY: JPIM, JPRB

IMPLICIT NONE
SAVE

PRIVATE
PUBLIC  :: YSCATTCOEFF, GET_SCATTIDXCOEFF

TYPE YSCATTCOEFF
  INTEGER (KIND=JPIM) :: I23, I89, I157, I165
  ! Coefficient for the incidence angle correction for 23-89
  REAL    (KIND=JPRB) :: ZA_23_89, ZB_23_89
  ! Coefficient for the incidence angle correction for 89-157
  REAL    (KIND=JPRB) :: ZA_89_157, ZB_89_157
  ! Coefficient for the incidence angle correction for 23-165
  REAL    (KIND=JPRB) :: ZA_23_165, ZB_23_165
END TYPE YSCATTCOEFF

INTEGER(KIND=JPIM), PARAMETER :: NINST = 3

TYPE(YSCATTCOEFF) :: YMCOEFF(NINST)

!       Index of channel  23  89 157 165  ZA ZB_23-89   
!                          ZA ZB_89-157             ZA ZB_23-165
DATA & 
& YMCOEFF(1) /YSCATTCOEFF( 1, 15,  0,  0, 0.0_JPRB, 0.0_JPRB, &
                         &   0.0_JPRB,  0.0_JPRB,      0.0_JPRB, 0.0_JPRB  )/, & ! AMSU-A
& YMCOEFF(2) /YSCATTCOEFF( 0,  1,  2,  0, 0.0_JPRB, 0.0_JPRB, &
                         & -46.94_JPRB, 0.248_JPRB,    0.0_JPRB, 0.0_JPRB  )/, & ! MHS/AMSU-B
& YMCOEFF(3) /YSCATTCOEFF( 1, 16, 17, 17, 0.0_JPRB, 0.0_JPRB, &
                         & -46.94_JPRB, 0.248_JPRB, -101.7_JPRB, 0.465_JPRB)/    ! ATMS

CONTAINS

! Function to return the appropriate coefficients and channel
! indices given a particular sensor ID. The return value of
! the function is TRUE if the sensor was recognised and FALSE
! if not.

FUNCTION GET_SCATTIDXCOEFF( KSENS_ID, YDCOEFF)

  USE YOMHOOK, ONLY : LHOOK, DR_HOOK 
  USE RTTOV_CONST, ONLY : INST_ID_AMSUA, INST_ID_AMSUB, INST_ID_MHS, INST_ID_ATMS

  INTEGER(KIND=JPIM), INTENT(IN) :: KSENS_ID          ! I: Sensor ID
  TYPE(YSCATTCOEFF), INTENT(OUT) :: YDCOEFF           ! O: Coefficients
  LOGICAL                        :: GET_SCATTIDXCOEFF ! O: Success = TRUE

  INTEGER (KIND=JPIM) :: I
  REAL (KIND=JPRB)    :: ZHOOK_HANDLE  

  IF (LHOOK) CALL DR_HOOK('GET_SCATTIDXCOEFF_MIX:GET_SCATTIDXCOEFF',0,ZHOOK_HANDLE) 

  GET_SCATTIDXCOEFF = .TRUE. 

  SELECT CASE(KSENS_ID)

    CASE(INST_ID_AMSUA)
      I=1
    CASE(INST_ID_AMSUB) 
      I=2
    CASE(INST_ID_MHS)
      I=2
    CASE(INST_ID_ATMS)
      I=3
    CASE DEFAULT
      GET_SCATTIDXCOEFF = .FALSE.

  END SELECT

  IF (GET_SCATTIDXCOEFF) THEN
    YDCOEFF = YMCOEFF(I)
  ENDIF

  IF (LHOOK) CALL DR_HOOK('GET_SCATTIDXCOEFF_MIX:GET_SCATTIDXCOEFF',1,ZHOOK_HANDLE) 

END FUNCTION GET_SCATTIDXCOEFF

END MODULE GET_SCATTIDXCOEFF_MIX
