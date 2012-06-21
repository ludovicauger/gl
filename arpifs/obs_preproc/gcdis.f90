      SUBROUTINE GCDIS(PLA1,PLO1,PLA2,PLO2,PDIS)

!**** SUBROUTINE GCDIS - FIND GREAT CIRCLE DISTANCE BETWEEN TWO POINTS

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995

!*    PURPOSE
!     -------

!        FIND GREAT CIRCLE DISTANCE BETWEEN TWO POINTS.

!**   INTERFACE
!     ---------

!     ***CALL GCDIS(PLA1,PLO1,PLA2,PLO2,PDIS)
!     WHERE PLA1 = LATITUDE  OF THE FIRST  POINT (IN RADIANS)
!           PLO1 = LONGITUDE OF THE FIRST  POINT (IN RADIANS)
!           PLA2 = LATITUDE  OF THE SECOND POINT (IN RADIANS)
!           PLO2 = LONGITUDE OF THE SECOND POINT (IN RADIANS)
!           PDIS = DISTANCE IN METERS

!        GCDIS IS CALLED BY VARIOUS SUBROUTINES

!*    METHOD
!     ------

!*    EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------

!     ------------------------------------------------------------------


      USE YOMCST   , ONLY : RA

!*
!     ------------------------------------------------------------------

!        1.       CALCULATE THE DISTANCE
!                 ----------------------

      IF(PLA1.EQ.PLA2 .AND. PLO1.EQ.PLO2) THEN
        PDIS = 0.
      ELSE
        ZX=COS(PLA1)*COS(PLA2)*COS(PLO1-PLO2)+SIN(PLA1)*SIN(PLA2)
        ZX=MAX(ZX,-1.)
        ZX=MIN(ZX,1.)
        PDIS = ACOS(ZX)*RA
      ENDIF
!*
!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------
      RETURN
      END SUBROUTINE GCDIS

