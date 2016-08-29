INTEGER FUNCTION GET_MODEL_GPSSOL()

! History:
! Original code Stephane Martinez 2006
! Modified      Paul Poli         2007/11/07 Add AROME option
!                                 Output is now: 0=ARPEGE
!                                                1=ALADIN
!                                                2=AROME

USE PARKIND1, ONLY:JPIM

IMPLICIT NONE

CHARACTER(LEN=20)  :: CLMOD
INTEGER(KIND=JPIM) :: KMODEL

! get model in  env
CALL GET_ENVIRONMENT_VARIABLE('MODEL_GPSSOL',CLMOD)

IF (TRIM(CLMOD) == 'ARPEGE') THEN
  KMODEL=0_JPIM
  WRITE(*,*)'get_model_gpssol: Working with 6-hour 4DVAR ARPEGE'
ELSE IF (TRIM(CLMOD) == 'ALADIN') THEN
  KMODEL=1_JPIM
  WRITE(*,*)'get_model_gpssol: Working with 6-hour 3DVAR ALADIN'
ELSE IF (TRIM(CLMOD) == 'AROME') THEN
  KMODEL=2_JPIM
  WRITE(*,*)'get_model_gpssol: Working with 3-hour 3DVAR AROME'
ELSE
  KMODEL=0_JPIM
  WRITE(*,*)'get_model_gpssol: Working with an unknown model: assuming ARPEGE'
END IF

GET_MODEL_GPSSOL=KMODEL

END FUNCTION GET_MODEL_GPSSOL
