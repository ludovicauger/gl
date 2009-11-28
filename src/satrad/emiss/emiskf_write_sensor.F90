!**** *EMISKF_WRITE_SENSOR*  - WRITE EMISSIVITY ATLASES TO FILES

!     Purpose.
!     --------
!     For a given sensor, write its emissivity atlases to files

!**   Interface.
!     ----------
!        *CALL* *EMISKF_WRITE_SENSOR (MSENSOR)

!        Explicit arguments :
!        --------------------
!        MSENSOR - sensor ID (as defined in ifs/module/yomtvrad.F90) (IN)

!        Implicit arguments :
!        --------------------
!        EMISKF  - array of sensor objects from MOD_EMISKF module (IN)

!     Method.
!     -------
!     For each emissivity atlas, call KFGRID_WRITE()

!     Externals.
!     ----------
!       KFGRID_WRITE

!     Reference.
!     ----------

!     Author.
!     -------
!       Blazej KRZEMINSKI  *ECMWF*

!     Modifications.
!     --------------
!       Original : 08-02-10
!
!     ------------------------------------------------------------------

SUBROUTINE EMISKF_WRITE_SENSOR (MSENSOR)

  USE PARKIND1, ONLY: JPIM, JPRB
  USE MOD_EMISKF
  USE YOMTVRAD, ONLY : MSENSOR_MHS, CHSENSOR

  IMPLICIT NONE

  INTEGER (KIND=JPIM), INTENT(IN) :: MSENSOR
  INTEGER (KIND=JPIM) :: I
  CHARACTER(LEN=4) :: S
  CHARACTER(LEN=100) :: PATH
  TYPE (EMISKF_SENSOR_TYPE), POINTER :: SE

  IF (MSENSOR==MSENSOR_MHS) RETURN

  SE => EMISKF(MSENSOR)%P
  DO I=1,SE%NKF
    WRITE (S,'(I4)') SE%I2C(I); S=ADJUSTL(S)
    PATH = 'emiskf.cycle/'//TRIM(CHSENSOR(SE%MSENSOR))//'_'//TRIM(S)//'.dat'
    CALL KFGRID_WRITE (SE%KF(I), PATH)
  ENDDO

END SUBROUTINE
