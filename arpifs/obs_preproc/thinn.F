      SUBROUTINE THINN

!**** SUBROUTINE THINN - CONTROL OF THINNING OF SATELLITE DATA

!          HEIKKI JARVINEN   ECMWF          15/AUG/1995

!*    PURPOSE
!     -------

!        REDUCE THE NUMBER OF SATELLITE REPORTS (TOVS/SATEM) TO AN
!     AFFORDABLE LEVEL. ADVAR QUALITY CONTROL HAS ALREADY BEEN
!     PERFORMED AT THIS STAGE.

!**   INTERFACE
!     ---------

!     ***CALL*THINN

!        THINN IS CALLED BY SUBROUTINE DECIS

!*    METHOD
!     ------

!*    EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------

!     ------------------------------------------------------------------


      USE YOMLUN   , ONLY : NULOUT

      IMPLICIT LOGICAL(L)

!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

      ZMINDS = 0.6
      ZFINDS = 2.5
!*
!     ------------------------------------------------------------------

!        2.       THINNING OF ACTIVE TOVS DATA
!                 ----------------------------

!*          2.0   INFORM

      WRITE(NULOUT,'('' *** THINNING OF TOVS DATA '')')
!*
!           2.1   ENSURE A MINIMUM DISTANCE BETWEEN ANY TOVS (50KM)

      CALL THITOV(ZMINDS)
!*
!           2.2   GO DOWN TO THE FINAL 250KM RESOLUTION

      CALL THITOV(ZFINDS)
!*
!     ------------------------------------------------------------------

!        3.       THINNING OF ACTIVE SSMI DATA
!                 ----------------------------

!*          3.0   INFORM

      WRITE(NULOUT,'('' *** THINNING OF SSMI DATA '')')
!*
!           3.1   ENSURE A MINIMUM DISTANCE BETWEEN ANY SSMI (50KM)

      CALL THISSM(ZMINDS)
!*
!           3.2   GO DOWN TO THE FINAL 250KM RESOLUTION

      ZFINDS2=ZFINDS/2.
      CALL THISSM(ZFINDS2)

!     ------------------------------------------------------------------

!        4.       RETURN
!                 ------
      RETURN
      END SUBROUTINE THINN
