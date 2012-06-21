      SUBROUTINE FINDL(PCMPPP,KSTDLE,PDIFF)

!**** SUBROUTINE FINDL - FIND CLOSEST STANDARD (MANDATORY) PRESSURE LEVEL

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995

!*    PURPOSE
!     -------

!        FIND CLOSEST STANDARD (MANDATORY) PRESSURE LEVEL AND THE DISTANCE
!     TO IT.

!**   INTERFACE
!     ---------

!     ***CALL FINDL(PCMPPP,KSTDLE,PDIFF)
!     WHERE PCMPPP = GIVEN PRESSURE OF OBSERVATION (IN PASCALS)
!           KSTDLE = INDEX OF CLOSEST STANDARD PRESSURE LEVEL
!           PDIFF  = DISTANCE TO THIS STD- LEVEL (IN PASCALS)

!        FINDL IS CALLED BY SUBROUTINE LEVEL

!*    METHOD
!     ------

!*    EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------

!     ------------------------------------------------------------------


      USE YOMLEVSE , ONLY : NSTDPL   ,RSTDPL

!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------
!*
!     ------------------------------------------------------------------

!        2.       FIND CLOSEST STD-PRESSURE LEVEL AND DISTANCE TO IT
!                 --------------------------------------------------

      KSTDLE = 1
      PDIFF  = ABS(PCMPPP - RSTDPL(1))
      DO J = 2, NSTDPL
        ZDIFF = ABS(PCMPPP - RSTDPL(J))
        IF(ZDIFF.LE.PDIFF) THEN
          PDIFF  = ZDIFF
          KSTDLE = J
        ENDIF
      ENDDO
!*
!     ------------------------------------------------------------------

!        3.       RETURN
!                 ------
      RETURN
      END SUBROUTINE FINDL

