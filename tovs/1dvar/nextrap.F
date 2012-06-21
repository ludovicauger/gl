      SUBROUTINE NEXTRAP(PROFIN,PROFOUT,MLTV)

!     Routine NEXTRAP called by ADVAR/RADTR to extrapolate profile from
!     ECMWF model (10mb) to 0.1mb required for RTTOV

!     (note MLTV must be supplied increasing in height-lowest first)

#include "param_1dvar.h"

!  Dummy Variables

      REAL, INTENT(IN)  :: PROFIN(JPTLNPF)
      REAL, INTENT(IN)  :: MLTV(4)
      REAL, INTENT(OUT) :: PROFOUT(JPTLNPF)

!  Local Variables

      REAL :: PMLTV(4)  = (/0.5,1.4,3.2,7.0/)
      REAL :: PEXTP(10) = (/0.1,0.2,0.5,1.0,1.5,2.0,3.0,4.0,5.0,7.0/)

      REAL :: EMLTV(4), TEXTP(10)

      INTEGER :: IL

! Start of routine
! ----------------

      PROFOUT = PROFIN               ! Copy array

      EMLTV(1:4) = MLTV(4:1:-1)      ! Reverse order of MLTV array

!  Interpolate available temperatures

      DO IL=3, 10
        CALL INTMLT(PMLTV,EMLTV,PEXTP(IL),TEXTP(IL),4)
      ENDDO

!  Assume very sophisticated lapse rate above 0.5mb

      TEXTP(2) = TEXTP(3) - 10.0
      TEXTP(1) = TEXTP(2) - 25.0

      PROFOUT(1:10)=TEXTP(1:10)    ! Assign values to required profile

! End of Routine
! --------------

      RETURN
      END SUBROUTINE NEXTRAP


      SUBROUTINE INTMLT(XJ,YJ,X,Y,N)     ! Linear LN(P) Interpolation

! Declarations
! ------------

      IMPLICIT NONE

      INTEGER, INTENT(IN)  :: N
      REAL,    INTENT(IN)  :: XJ(N),YJ(N)
      REAL,    INTENT(IN)  :: X
      REAL,    INTENT(OUT) :: Y

      REAL    :: GRAD
      INTEGER :: J
      LOGICAL :: found

! Start of Routine
! ----------------

      found = .FALSE.
      DO J=1, N-1
        IF ((X >= XJ(J)) .AND. (X <= XJ(J+1))) THEN
          GRAD = (YJ(J+1) - YJ(J))/(LOG(XJ(J+1)) - LOG(XJ(J)))
          Y = GRAD*(LOG(X) - LOG(XJ(J))) + YJ(J)
          found = .TRUE.
          EXIT
        ENDIF
      ENDDO

      IF (.NOT. found) CALL ABOR1('NO LEVELS FOUND')

! End of Routine
! --------------

      RETURN
      END SUBROUTINE INTMLT





