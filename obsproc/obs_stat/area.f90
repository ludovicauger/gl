      SUBROUTINE AREA(PLAT,KAREA,KA)

!**** SUBROUTINE AREA - FIND OUT AREA

!        D. VASILJEVIC    ECMWF     30/09/93

!     PURPOSE
!     -------

!        GEOGRAPHICAL AREA DEFINITION FOR RMS STATS.

!     INTERFACE
!     ---------

!        CALL AREA(PLAT,KAREA,KA)
!     WHERE:
!           PLAT  = LATITUDE
!           KAREA = AREA TYPE (GT 0 - GLOBAL)
!           KA    = AREA INDEX

!        AREA IS CALLED BY DEPOI, DEP3D AND DEP4D

!     METHOD
!     ------


!     EXTERNALS
!     ---------

!        NONE
!*
!-----------------------------------------------------------------------


!        1              AREA DEFINITION
!                       ---------------

!*          1.0         GLOBAL (SET AREA INDEX TO 1)

      IF(KAREA.GT.0)              THEN
        KA=1

!*          1.1         N. HEMISPHERE

      ELSEIF(PLAT.LE. 90.0.AND.
     &        PLAT.GE. 20.0     ) THEN
        KA=1

!*          1.2         TROPICAL BELT

      ELSEIF(PLAT.LT. 20.0.AND.
     &        PLAT.GT.-20.0     ) THEN
        KA=2

!*          1.3         S. HEMISPHERE

      ELSEIF(PLAT.LE.-20.0.AND.
     &        PLAT.GE.-90.0     ) THEN
        KA=3
      ENDIF
!*
!-----------------------------------------------------------------------


!        2.             RETURN
!                       ------
      RETURN
      END SUBROUTINE AREA



