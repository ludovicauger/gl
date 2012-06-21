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


USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KA
INTEGER(KIND=JPIM) :: KAREA

!     DUMMY REAL SCALARS
REAL(KIND=JPRB) :: PLAT

IF(KAREA > 0)              THEN
  KA=1

!*          1.1         N. HEMISPHERE

ELSEIF(PLAT <=  90.0_JPRB.AND.PLAT >=  20.0_JPRB     ) THEN
  KA=1

!*          1.2         TROPICAL BELT

ELSEIF(PLAT <  20.0_JPRB.AND.PLAT > -20.0_JPRB     ) THEN
  KA=2

!*          1.3         S. HEMISPHERE

ELSEIF(PLAT <= -20.0_JPRB.AND.PLAT >= -90.0_JPRB     ) THEN
  KA=3
ENDIF
!*
!-----------------------------------------------------------------------


!        2.             RETURN
!                       ------
RETURN
END SUBROUTINE AREA




