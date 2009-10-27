!**** *KFGRID_WRITE* - WRITE KALMAN FILTER GRID TO A FILE

!     Purpose.
!     --------
!       Write Kalman Filter Grid to a file

!**   Interface.
!     ----------
!        *CALL* *KFGRID_WRITE (KF, PATH)

!        Explicit arguments :
!        --------------------
!          KF      - Kalman Filter Grid object (IN)
!          PATH    - file path

!        Implicit arguments :
!        --------------------
!          None

!     Method.
!     -------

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

SUBROUTINE KFGRID_WRITE (KF, PATH)

  USE PARKIND1, ONLY: JPIM, JPRB
  USE MOD_KFGRID

  IMPLICIT NONE

#include "abor1.intfb.h"

  TYPE (KFGRID_TYPE), INTENT(INOUT) :: KF
  CHARACTER(*), INTENT(IN)          :: PATH

  INTEGER (KIND=JPIM) :: IX,IY,K,L,N,NPT,U,RET
  ! count gridpoints
  NPT=0
  DO IX=1,KF%NX
    DO IY=1,KF%NY
      IF (KF%NOBS(IX,IY)>0) NPT=NPT+1
    ENDDO
  ENDDO
  U = KFGRID_WRITE_UNIT
  OPEN(U, STATUS="UNKNOWN", FILE=PATH, IOSTAT=RET)
  IF (RET==0) WRITE(U,'(A12)',IOSTAT=RET) "KFGRID_V0" !format id
  IF (RET==0) WRITE(U,'(I10)',IOSTAT=RET)  KF% NX
  IF (RET==0) WRITE(U,'(I10)',IOSTAT=RET)  KF% NY
  IF (RET==0) WRITE(U,'(I10)',IOSTAT=RET)  KF% N     !dimension in model space
  IF (RET==0) WRITE(U,'(I10)',IOSTAT=RET)  KF% M     !dimension in obs space
  IF (RET==0) WRITE(U,'(I10)',IOSTAT=RET)  NPT
  IF (RET/=0) CALL ABOR1("KFGRID_WRITE(): error writing header of "//path)
  DO IX=1,KF%NX
    DO IY=1,KF%NY
      IF (KF%NOBS(IX,IY) > 0) THEN
        ! grid indices
        IF (RET==0) WRITE(U,'(I10,I10)', IOSTAT=RET) IX, IY
        ! state vector
        IF (RET==0) WRITE(U,'(E14.6)', IOSTAT=RET) (KF%X(IX,IY,K),K=1,KF%N)
        ! covariance matrix
        DO K=1,KF%N
          IF (RET==0) WRITE(U,'(100E14.6)',IOSTAT=RET) (KF%P(IX,IY,K,L),L=1,KF%N)
        ENDDO
        IF (RET==0) WRITE(U,'(I10)', IOSTAT=RET) KF%NOBS(IX,IY)
        IF (RET<0) CALL ABOR1('KFGRID_WRITE(): error writing atlas file')
      ENDIF
    ENDDO
  ENDDO
  CLOSE(U)
  RETURN
END SUBROUTINE

