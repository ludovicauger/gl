!**** *EMISKF_MSG*  - PRINT MESSAGE

!     Purpose.
!     --------
!     For internal use in EMISKF_* routines.
!     Make diagnostic printing independent of environment in which
!     EMISKF module is used (parallel / sequential / part of IFS / standalone?)

!**   Interface.
!     ----------
!        *CALL* *EMISKF_MSG (VIEW)

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        EMISKF_MSG_STRING from MOD_EMISKF module

!     Method.
!     -------
!        - In the calling subroutine, set EMISKF_MSG_STRING first
!        - Then call EMISKF_MSG()

!     Externals.
!     ----------
!        None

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

SUBROUTINE EMISKF_MSG(S)

  USE PARKIND1, ONLY: JPIM, JPRB
  USE MOD_EMISKF, ONLY: EMISKF_PRINT_UNIT, EMISKF_MYPROC
  USE YOMHOOK, ONLY: LHOOK, DR_HOOK

  IMPLICIT NONE

  CHARACTER(LEN=*) :: S
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('EMISKF_MSG',0,ZHOOK_HANDLE)

  IF (EMISKF_MYPROC==1) THEN
    IF (EMISKF_PRINT_UNIT<0) THEN
      WRITE(*,*) S
    ELSE
      WRITE(EMISKF_PRINT_UNIT,*) S
    ENDIF
  ENDIF

  IF (LHOOK) CALL DR_HOOK('EMISKF_MSG',1,ZHOOK_HANDLE)

END SUBROUTINE
