SUBROUTINE ONEDVAR_CLOUDTEST(KSENS_ID, K1D_Y, PTB_OBS, LD_PROF)

!****-------------------------------------------------------------------
!**** *ONEDVAR_CLOUDTEST* - ONEDVAR FAST SCREENING CHECK
!****-------------------------------------------------------------------
!     PURPOSE.   ONEDVAR SCREENING
!     --------
!          Performs a simple test on MW radiances over ocean to make a rough
!          estimate of the cloud liquid water path (LWP).  
!          LWP > 0.01 kg/m^2 is considered to be possibly rain-affected
!          and hence passes test.  If the 37V channel is close
!          enough to the 37H channel, this is another possible
!          indicator of rain.
!       

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :  KSENS_ID, PTB_OBS,LD_PROF3,LD_PROF4
!        --------------------

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------
!        Called by ONEDVAR_FSTSCRN

!     AUTHOR.
!     -------
!        JOHN HAGUE   *ECMWF*  22-Nov-2005

!     MODIFICATIONS.
!     --------------
!        Changed to be for a single profile, expanded to different sensors. Chris O'Dell, 17 Oct 2006
!        Renamed onedvar_cloudtest from old name (onedvar_fstscrn), 17 Jan 2006
!     ------------------------------------------------------------------


USE PARKIND1     , ONLY: JPIM, JPRB
USE YOMHOOK      , ONLY: LHOOK, DR_HOOK
USE YOMONEDVAR   , ONLY: RLIMIT_DTB

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KSENS_ID ! The sensor ID number.  Eg, SSM/I=6, TMI=17.
INTEGER(KIND=JPIM), INTENT(IN) :: K1D_Y    ! Number of channels
REAL(KIND=JPRB), INTENT(IN), DIMENSION (K1D_Y) :: PTB_OBS ! TB obs for a single profile.
LOGICAL, INTENT(OUT) :: LD_PROF            ! True if rain possible, false otherwise.

REAL    (KIND=JPRB) :: ZLWP
REAL    (KIND=JPRB) :: ZHOOK_HANDLE
INTEGER (KIND=JPIM) :: ICHAN_22V, ICHAN_37V, ICHAN_37H
LOGICAL             :: LLSENS_FOUND

IF (LHOOK) CALL DR_HOOK('ONEDVAR_CLOUDTEST',0,ZHOOK_HANDLE)

LD_PROF = .FALSE.
LLSENS_FOUND = .FALSE.

SELECT CASE(KSENS_ID)
CASE(6)  ! SSM/I
  ICHAN_22V = 3
  ICHAN_37V = 4
  ICHAN_37H = 5
CASE(17) ! AMSR
  ICHAN_22V = 7
  ICHAN_37V = 9
  ICHAN_37H =10
CASE(10) ! SSMIS
  ICHAN_22V = 14
  ICHAN_37V = 16
  ICHAN_37H = 15
CASE(9) ! TMI
  ICHAN_22V = 5
  ICHAN_37V = 6
  ICHAN_37H = 7     
CASE DEFAULT
  ICHAN_22V = 0
  ICHAN_37V = 0
  ICHAN_37H = 0
END SELECT
IF (ICHAN_22V > 0) LLSENS_FOUND = .TRUE. 

ZLWP = 0.0_JPRB

IF (LLSENS_FOUND) THEN

  ! Simple LWP determination from 22 & 37 GHz channels
  IF (PTB_OBS (ICHAN_22V) < 280.0_JPRB .AND. PTB_OBS (ICHAN_37V) < 280.0_JPRB) &
    & ZLWP = 4.2993 + 0.399635 * LOG(280.0 - PTB_OBS (ICHAN_22V)) - &
    & 1.406920 * LOG(280.0 - PTB_OBS (ICHAN_37V))

  IF (ZLWP > 0.01) LD_PROF = .TRUE.

  ! IF 37V is close enough to 37H, this also indicates rain/snow
  IF ((PTB_OBS (ICHAN_37V) - PTB_OBS (ICHAN_37H)) < RLIMIT_DTB) LD_PROF = .TRUE.

ENDIF

IF (LHOOK) CALL DR_HOOK('ONEDVAR_CLOUDTEST',1,ZHOOK_HANDLE)

END SUBROUTINE ONEDVAR_CLOUDTEST

