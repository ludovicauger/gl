!**** *EMISKF_INIT_SENSOR*  - INITIALIZE EMISSIVITY ATLASES FOR A SENSOR

!     Purpose.
!     --------
!     Initialize Kalman Filter Grids (emissivity atlases) for a sensor.

!**   Interface.
!     ----------
!        *CALL* *EMISKF_INIT_SENSOR (MSENSOR, NCHAN, CHANLIST)

!        Explicit arguments :
!        --------------------
!        MSENSOR  - sensor ID (as defined in ifs/module/yomtvrad.F90) (IN)
!        NCHAN    - number of channels (IN)
!        CHANLIST(1:NCHAN) - emissivity channel number for each sensor channel (IN)
!                    (example: AMSU-A uses ch.3 to calulate emissivity, so this
!                     array will be 15 element array filled with 3)

!        Implicit arguments :
!        --------------------
!          EMISKF - array of sensors from MOD_EMISKF module

!     Method.
!       * Initialize Kalman Filter Grids (atlases) for a sensor
!           - try to read each atlas from file
!           - if a file doesn't exist, atlas will be cold-started

!     Externals.
!     ----------
!          (NONE)

!     Reference.
!     ----------

!     Author.
!     -------
!        Blazej KRZEMINSKI  *ECMWF*

!     Modifications.
!     --------------
!        Original : 08-02-10
!
!     ------------------------------------------------------------------

SUBROUTINE EMISKF_INIT_SENSOR (MSENSOR, NCHAN, CHANLIST)

  USE PARKIND1, ONLY: JPIM, JPRB
  USE MOD_KFGRID
  USE MOD_EMISKF
  USE YOMTVRAD
  USE YOMLUN, ONLY: NULOUT
  USE YOMHOOK, ONLY: LHOOK, DR_HOOK

  IMPLICIT NONE

#include "abor1.intfb.h"

  INTEGER (KIND=JPIM), INTENT(IN) :: MSENSOR
  INTEGER (KIND=JPIM), INTENT(IN) :: NCHAN
  INTEGER (KIND=JPIM), INTENT(IN) :: CHANLIST(1:NCHAN)

  TYPE (EMISKF_SENSOR_TYPE), POINTER :: SE
  INTEGER (KIND=JPIM)  :: I,J,NKF,RET,CH,N,M,MAXCHAN
  CHARACTER (LEN=100)  :: PATH
  CHARACTER (LEN=4)    :: S
  LOGICAL              :: EXIST
  INTEGER (KIND=JPIM)  :: SEEN(NCHAN)
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('EMISKF_INIT_SENSOR',0,ZHOOK_HANDLE)

  IF (MSENSOR==MSENSOR_MHS) THEN
    CALL EMISKF_MSG ('EMISKF: skipping  '//TRIM(CHSENSOR(MSENSOR))//&
    ' initialization, AMSU-B atlas will be used instead')
    IF (LHOOK) CALL DR_HOOK('EMISKF_INIT_SENSOR',1,ZHOOK_HANDLE)
    RETURN
  ENDIF

  ALLOCATE (EMISKF(MSENSOR)%P)
  SE => EMISKF(MSENSOR)%P
  SE%MSENSOR = MSENSOR
  SE%MAXCHAN = NCHAN

  ! Construct C2I array (mapping of channel number to SE%KF(:) array index).
  ! Determine how many Kalman Filter Grids is needed (SE%NKF)

  ALLOCATE (SE% C2I(SE%MAXCHAN), STAT=RET)
  IF (RET/=0) CALL ABOR1("EMISKF_INIT_SENSOR(): allocation error")
  SEEN(:) = -1
  SE%C2I(:) = 0
  SE%NKF=0
  DO I = 1, NCHAN
    J = CHANLIST(I)
    IF (SEEN(J)==-1) THEN
      SE%NKF = SE%NKF + 1
      SEEN(J) = SE%NKF
    END IF
    SE%C2I(I) = SEEN(J)
  ENDDO
  IF (SE%NKF==0) THEN
    CALL EMISKF_DELETE_SENSOR (MSENSOR)
    IF (LHOOK) CALL DR_HOOK('EMISKF_INIT_SENSOR',1,ZHOOK_HANDLE)
    RETURN !no Kalman Filter needed
  ENDIF

  ! construct I2C array (mapping of SE%KF(:) array index to channel number)

  ALLOCATE (SE%I2C(SE%NKF), STAT=RET)
  IF (RET==0) ALLOCATE (SE%KF(SE%NKF), STAT=RET)
  IF (RET/=0) CALL ABOR1("EMISKF_INIT_SENSOR(): allocation error (2)")
  DO I=1,NCHAN
    SE%I2C(SE%C2I(I)) = CHANLIST(I)
  ENDDO


  ! initialize Kalman Filter Grids (emissivity atlases)

  DO I = 1, SE%NKF

    ! create atlas path

    CH=SE%I2C(I)
    WRITE (S,'(I4)') CH; S=ADJUSTL(S)
    PATH = 'emiskf.unformatted/'//TRIM(CHSENSOR(MSENSOR))//'_'//TRIM(S)//'.bin'

    INQUIRE (FILE=PATH, EXIST=EXIST)

    IF (EXIST) THEN

      !warm start of an atlas

      CALL EMISKF_MSG ('EMISKF: warm start of '//TRIM(CHSENSOR(MSENSOR))// &
                & ' channel '//TRIM(S)//' from ./'//TRIM(PATH))

      CALL KFGRID_INIT_FROM_FILE (SE%KF(I), PATH)
      IF (SE%KF(I)%N /= EMISKF_CFG_N(MSENSOR) .OR. &
          SE%KF(I)%M /= EMISKF_CFG_M(MSENSOR)) THEN
        CALL ABOR1("EMISKF_INIT_SENSOR(): IFS setup inconsistent with the input file")
      ENDIF

    ELSE

      !cold start of an atlas

      CALL EMISKF_MSG ('EMISKF: ./'//TRIM(PATH)//' not found, cold-starting '// &
                & TRIM(CHSENSOR(MSENSOR))//' channel '//TRIM(S)//' atlas')

      CALL KFGRID_INIT (SE%KF(I), EMISKF_CFG_NLON(MSENSOR), EMISKF_CFG_NLAT(MSENSOR), &
                       EMISKF_CFG_N(MSENSOR), EMISKF_CFG_M(MSENSOR))

    ENDIF

    M = SE%KF(I)% M
    N = SE%KF(I)% N
    SE%KF(I)% Q  (1:N,1:N) = EMISKF_CFG_Q  (MSENSOR,1:N,1:N)
    SE%KF(I)% Q0 (1:N,1:N) = EMISKF_CFG_Q0 (MSENSOR,1:N,1:N)
    SE%KF(I)% R  (1:M,1:M) = EMISKF_CFG_R  (MSENSOR,1:M,1:M)

  ENDDO

  IF (LHOOK) CALL DR_HOOK('EMISKF_INIT_SENSOR',1,ZHOOK_HANDLE)

END SUBROUTINE
