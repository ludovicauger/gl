      SUBROUTINE THINN

!**** SUBROUTINE THINN - CONTROL OF THINNING OF SATELLITE DATA

!          HEIKKI JARVINEN   ECMWF          15/AUG/1995

!*    PURPOSE
!     -------

!        REDUCE THE NUMBER OF SATELLITE REPORTS (TOVS/SATEM-SSMI/SATOB)
!     TO AN AFFORDABLE LEVEL. ADVAR QUALITY CONTROL HAS ALREADY BEEN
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
      USE YOMSCC   , ONLY : RMIND_TOV,   RFIND_TOV,
     &                      RMIND_SSMI,  RFIND_SSMI,
     &                      RMIND_SATOB, RFIND_SATOB

      IMPLICIT LOGICAL(L)

!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

!*
!     ------------------------------------------------------------------

!        2.       THINNING OF ACTIVE TOVS DATA
!                 ----------------------------

!*          2.0   INFORM

      WRITE(NULOUT,'('' *** THINNING OF TOVS DATA '')')
!*
!           2.1   ENSURE A MINIMUM DISTANCE BETWEEN ANY TOVS (50KM)

      ZZ = RMIND_TOV
      CALL THITOV(ZZ)
!*
!           2.2   GO DOWN TO THE FINAL 250KM RESOLUTION

      ZZ = RFIND_TOV
      CALL THITOV(ZZ)
!*
!     ------------------------------------------------------------------

!        3.       THINNING OF ACTIVE SSMI DATA
!                 ----------------------------

!*          3.0   INFORM

      WRITE(NULOUT,'('' *** THINNING OF SSMI DATA '')')
!*
!           3.1   ENSURE A MINIMUM DISTANCE BETWEEN ANY SSMI (50KM)

      ZZ = RMIND_SSMI
      CALL THISSM(ZZ)
!*
!           3.2   GO DOWN TO THE FINAL 250KM RESOLUTION

      ZZ = RFIND_SSMI
      CALL THISSM(ZZ)

!*
!     ------------------------------------------------------------------

!        4.       THINNING OF ACTIVE SATOB DATA
!                 -----------------------------

!*          4.0   INFORM

      WRITE(NULOUT,'('' *** THINNING OF SATOB DATA '')')
!*
!           4.1   ENSURE A MINIMUM DISTANCE BETWEEN ANY SATOB (50KM)

      ZZ = RMIND_SATOB
      CALL THISAT(ZZ)
!*
!           4.2   GO DOWN TO THE FINAL 250KM RESOLUTION

      ZZ = RFIND_SATOB
      CALL THISAT(ZZ)

!     ------------------------------------------------------------------

!        5.       RETURN
!                 ------
      RETURN
      END SUBROUTINE THINN
