      SUBROUTINE REFTIM(KDATE, KTIME, KRFTIM)

!**** SUBROUTINE REFTIM - TIME IN MINUTES ELAPSED FROM A REFERENCE DATE

!          HEIKKI JARVINEN   ECMWF          15/NOV/1995

!*    PURPOSE
!     -------

!        TIME IN MINUTES ELAPSED FROM A REFERENCE DATE

!**   INTERFACE
!     ---------

!     ***CALL*REFTIM(KDATE, KTIME, KRFTIM)
!     WHERE KDATE  = DATE IN THE FORM YYYYMMDD
!           KTIME  = TIME IN THE FORM HHMMSS
!           KRFTIM = REFERENCE TIME IN MINUTES SINCE 1/1/1970

!        REFTIM IS CALLED BY VARIOUS ROUTINES

!*    METHOD
!     ------

!        NOTE: SECONDS ARE TRUNCATED (NOT ROUNDED) AWAY

!*    EXTERNALS
!     ---------

!        IYMD2C - 

!**   MODIFICATIONS
!     -------------

!     ------------------------------------------------------------------

      IMPLICIT LOGICAL(L)

      INTEGER, INTENT(IN)  :: KDATE, KTIME
      INTEGER, INTENT(OUT) :: KRFTIM

      INTEGER, PARAMETER :: JPHOUPDAY = 24
      INTEGER, PARAMETER :: JPMINPHOU = 60
      INTEGER, PARAMETER :: JPMINYEAR = 1970
      INTEGER, PARAMETER :: JPREFYEAR = JPMINYEAR*10000
      INTEGER  IYMD2C
      EXTERNAL IYMD2C     ! ECLIB-routine
!*
!     ------------------------------------------------------------------

!        1.       REFERENCE TIME
!                 --------------

      IHH = KTIME/10000         ! HOURS
      IMM = MOD(KTIME/100, 100) ! MINUTES
      ISS = MOD(KTIME,100)      ! SECONDS WILL BE TRUNCATED AWAY

      KRFTIM = 
     &     IYMD2C(KDATE-JPREFYEAR) * JPHOUPDAY * JPMINPHOU +
     &     IHH * JPMINPHOU + IMM

      END SUBROUTINE REFTIM


