!**** *EMISKF_WRITE_ATLAS*  - WRITE EMISSIVITY ATLASES TO FILES

!     Purpose.
!     --------
!     Write emissivity atlases to files

!**   Interface.
!     ----------
!        *CALL* *EMISKF_WRITE_ATLAS

!        Explicit arguments :
!        --------------------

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

SUBROUTINE EMISKF_WRITE_ATLAS

  USE PARKIND1, ONLY: JPIM, JPRB
  USE MOD_EMISKF, ONLY: EMISKF

  IMPLICIT NONE

  INTEGER (KIND=JPIM) :: I
  CHARACTER(LEN=3) :: S
  CHARACTER(LEN=100) :: PATH

  DO I=1,EMISKF%NKF
    WRITE (S,'(I3)') NINT(EMISKF%FREQUENCY(I)); S=ADJUSTL(S)
    PATH = 'emiskf.cycle/MW_'//TRIM(S)//'.dat'
    CALL KFGRID_WRITE (EMISKF%KF(I), PATH)
  ENDDO

END SUBROUTINE
