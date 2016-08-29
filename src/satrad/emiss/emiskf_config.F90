!**** *EMISKF_CONFIG*  - CONFIGURE REQUIREMENTS FOR EMISSIVITY ATLAS

!     Purpose.
!     --------
!     Configure requirements for emissivity atlas.

!**   Interface.
!     ----------
!        *CALL* *EMISKF_CONFIG (INST_ID, NCHAN, CHANS, EMISCHANS)

!        Explicit arguments :
!        --------------------
!        INST_ID  - sensor ID (as defined in ifs/module/yomsats.F90) (IN)
!        NCHAN    - number of channels (IN)
!        CHANS(1:NCHAN) - channel numbers for which to use atlas
!        EMISCHANS(1:NCHAN) - emissivity channel number for each sensor channel (IN)
!                    (example: AMSU-A uses ch.3 to calulate emissivity, so this
!                     array will be 15 element array filled with 3)

!        Implicit arguments :
!        --------------------
!          EMISKF - emissivity atlas structure from MOD_EMISKF module

!     Method.
!       * Configure Kalman Filter Grids (atlases) for a sensor
!           - set up required indices etc.

!     Externals.
!     ----------
!          (NONE)

!     Reference.
!     ----------

!     Author.
!     -------
!        Niels Bormann  *ECMWF*

!     Modifications.
!     --------------
!        Original : 03-12-13
!
!     ------------------------------------------------------------------

SUBROUTINE EMISKF_CONFIG (INST_ID, NCHAN, CHANS, EMISCHANS)

  USE PARKIND1, ONLY: JPIM, JPRB
  USE MOD_EMISKF, ONLY: EMISKF, LUT_EMISCHAN
  USE YOMLUN, ONLY: NULOUT
  USE RTTOV_CONST, ONLY: NINST
  USE YOMHOOK, ONLY: LHOOK, DR_HOOK

  IMPLICIT NONE

#include "abor1.intfb.h"

  INTEGER (KIND=JPIM), INTENT(IN) :: INST_ID
  INTEGER (KIND=JPIM), INTENT(IN) :: NCHAN
  INTEGER (KIND=JPIM), INTENT(IN) :: CHANS(1:NCHAN)
  INTEGER (KIND=JPIM), INTENT(IN) :: EMISCHANS(1:NCHAN)


  INTEGER (KIND=JPIM)  :: I, CHAN, EMISCHAN
  INTEGER (KIND=JPIM)  :: J, IDX
  INTEGER (KIND=JPIM)  :: MAXCHAN
  INTEGER (KIND=JPIM), ALLOCATABLE  :: DUMC2I(:,:)
  CHARACTER(LEN=2), ALLOCATABLE     :: DUMC2POL(:,:)
  REAL(KIND=JPRB) :: FREQUENCY
  CHARACTER(LEN=2):: POLARISATION
  REAL(KIND=JPRB), ALLOCATABLE :: DUMFREQUENCY(:) 

  REAL(KIND=JPRB) :: ZHOOK_HANDLE

!==============================================================
  IF (LHOOK) CALL DR_HOOK('EMISKF_CONFIG',0,ZHOOK_HANDLE)

  ! First, make sure we have enough space for the channel look up tables
  
  MAXCHAN = MAXVAL(CHANS)

  IF(MAXCHAN > EMISKF%MAXCHAN)THEN
    IF(ASSOCIATED( EMISKF%C2I ))THEN
      ALLOCATE(DUMC2I(0:NINST-1,EMISKF%MAXCHAN))
      DUMC2I(0:NINST-1,1:EMISKF%MAXCHAN) = EMISKF%C2I(0:NINST-1,1:EMISKF%MAXCHAN)
      DEALLOCATE(EMISKF%C2I)
      NULLIFY(EMISKF%C2I)
    ENDIF
    IF(ASSOCIATED( EMISKF%C2POL ))THEN
      ALLOCATE(DUMC2POL(0:NINST-1,EMISKF%MAXCHAN))
      DUMC2POL(0:NINST-1,1:EMISKF%MAXCHAN) = EMISKF%C2POL(0:NINST-1,1:EMISKF%MAXCHAN)
      DEALLOCATE(EMISKF%C2POL)
      NULLIFY(EMISKF%C2POL)
    ENDIF
    ALLOCATE(EMISKF%C2I(0:NINST-1,MAXCHAN))
    ALLOCATE(EMISKF%C2POL(0:NINST-1,MAXCHAN))
    EMISKF%C2I(0:NINST-1,1:EMISKF%MAXCHAN) = DUMC2I(0:NINST-1,1:EMISKF%MAXCHAN)
    EMISKF%C2POL(0:NINST-1,1:EMISKF%MAXCHAN) = DUMC2POL(0:NINST-1,1:EMISKF%MAXCHAN)
    IF(ALLOCATED(DUMC2I)) DEALLOCATE(DUMC2I)
    IF(ALLOCATED(DUMC2POL)) DEALLOCATE(DUMC2POL)
    EMISKF%MAXCHAN = MAXCHAN
  ENDIF

  ! Now consider the configuration request

  DO I = 1, NCHAN
    CHAN = CHANS(I)
    EMISCHAN = EMISCHANS(I)

    ! Check whether we know this emissivity channel
    FREQUENCY = -999.0_JPRB
    DO J = 1, SIZE(LUT_EMISCHAN)
      IF(      LUT_EMISCHAN(J)%SENSOR == INST_ID &
       & .AND. LUT_EMISCHAN(J)%EMISCHAN == EMISCHAN)THEN
        FREQUENCY    = LUT_EMISCHAN(J)%FREQUENCY
        POLARISATION = LUT_EMISCHAN(J)%POLARISATION
        EXIT
      ENDIF
    END DO
    IF(FREQUENCY < 0.0_JPRB)THEN
      CALL ABOR1("EMISKF_CONFIG(): unknown emissivity channel requested")
    ENDIF

    ! Check whether we already require this channel
    IDX = -1
    DO J = 1, EMISKF%NKF
      IF(FREQUENCY == EMISKF%FREQUENCY(J))THEN
        IDX = J
        EXIT
      ENDIF
    ENDDO

    IF(IDX > 0)THEN
      ! Known frequency: just set up indices
      EMISKF%C2I(INST_ID,CHAN)   = IDX
      EMISKF%C2POL(INST_ID,CHAN) = POLARISATION
    ELSE
      ! New frequency: add to the list
      IF(EMISKF%NKF > 0)THEN
        ALLOCATE(DUMFREQUENCY(EMISKF%NKF))
        DUMFREQUENCY(:) = EMISKF%FREQUENCY(:)
        DEALLOCATE(EMISKF%FREQUENCY) 
        NULLIFY(EMISKF%FREQUENCY) 
      ENDIF
      ALLOCATE(EMISKF%FREQUENCY(EMISKF%NKF+1))
      IF(EMISKF%NKF > 0)THEN
        EMISKF%FREQUENCY(1:EMISKF%NKF) = DUMFREQUENCY(:)
        DEALLOCATE(DUMFREQUENCY)
      ENDIF
      EMISKF%NKF = EMISKF%NKF + 1
      EMISKF%FREQUENCY(EMISKF%NKF) = FREQUENCY
      EMISKF%C2I(INST_ID,CHAN) = EMISKF%NKF
      EMISKF%C2POL(INST_ID,CHAN) = POLARISATION
    ENDIF

  ENDDO
  
  IF (LHOOK) CALL DR_HOOK('EMISKF_CONFIG',1,ZHOOK_HANDLE)

END SUBROUTINE
